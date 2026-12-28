"""EXP-046: correlated field noise and bounded uncertainty for 229Th3+ QCCD."""
from __future__ import annotations
import argparse,csv,json,math
from dataclasses import asdict,dataclass,replace
from pathlib import Path
import numpy as np
from scipy.constants import h,k as k_B
from scipy.optimize import brentq
from scipy.stats import spearmanr
from numpy.polynomial.hermite import hermgauss
from .exp018_coherence import FrequencyNoise,filter_variance
from .exp022_entanglement import I,X,Z,TARGET
from .exp039_advanced_rb import superop,unitary,local_pair_channel
from .exp045_reference_comparison import TH,Environment,local_noise,avg_metrics,ms_channel,transport,valid,probability

SPECIES="229Th3+"
ENCODING="nuclear ground/isomer; active electronic control or hypothetical storage idle"
# Reported half-life endpoint anchors inherited from EXP-045. Every other
# susceptibility, distribution or environment value here is hypothetical.
@dataclass(frozen=True)
class Settings:
    half_life_s:float=1400.
    ambient_K:float=300.
    mode_temperature_K:float=0.00001577
    magnetic_bias_uT:float=0.
    magnetic_rms_uT:float=1.
    magnetic_hz_per_uT:float=1.
    magnetic_rho:float=.8
    electric_rms_V_m:float=1.
    electric_hz_per_V_m:float=.2
    electric_tau_s:float=.05
    electric_rho:float=.3
    laser_rms_hz:float=.6
    laser_tau_s:float=.2
    laser_rho:float=1.
    markov_rate_s:float=.1
    markov_rho:float=.2
    magnetic_relaxation_weight:float=.01
    thermal_relaxation_weight:float=.1
    heating_th_300K:float=10.
    heating_temperature_exponent:float=1.
    trap_hz:float=1e6
    ms_detuning_hz:float=1.
    angle_error_fraction:float=.01
    crosstalk_rad:float=.05
    spectator_contrast:float=.99
    active_loss_scale:float=1.
    def __post_init__(self):
        for key in ("half_life_s","ambient_K","trap_hz","electric_tau_s","laser_tau_s"):
            valid(key,getattr(self,key),strict=True)
        for key in ("mode_temperature_K","magnetic_rms_uT","electric_rms_V_m","laser_rms_hz","markov_rate_s",
                    "magnetic_relaxation_weight","thermal_relaxation_weight","heating_th_300K","active_loss_scale"):
            valid(key,getattr(self,key))
        for key in ("magnetic_bias_uT","magnetic_hz_per_uT","electric_hz_per_V_m","heating_temperature_exponent",
                    "ms_detuning_hz","angle_error_fraction","crosstalk_rad"):
            if not math.isfinite(getattr(self,key)):raise ValueError(key+" must be finite")
        for key in ("magnetic_rho","electric_rho","laser_rho","markov_rho"):
            v=getattr(self,key)
            if not math.isfinite(v) or not -1<=v<=1:raise ValueError(key+" outside [-1,1]")
        probability("spectator contrast",self.spectator_contrast)

def thermal_nbar(temp,frequency):
    valid("temperature",temp);valid("frequency",frequency,strict=True)
    if temp==0:return 0.
    x=h*frequency/(k_B*temp)
    return 0. if x>700 else float(1/math.expm1(x))

def rates(p):
    # Explicit phenomenological extra relaxation, not a nuclear calculation.
    magnetic=p.magnetic_relaxation_weight*((p.magnetic_bias_uT/10)**2+(p.magnetic_rms_uT/10)**2)
    thermal=p.thermal_relaxation_weight*(p.ambient_K/300-1)**2
    intrinsic=math.log(2)/p.half_life_s
    return {"intrinsic":intrinsic,"effective":intrinsic*(1+magnetic+thermal),
            "magnetic_relative_increment":magnetic,"thermal_relative_increment":thermal}

def noises(p):
    return [(FrequencyNoise("magnetic static",abs(p.magnetic_hz_per_uT)*p.magnetic_rms_uT),p.magnetic_rho),
            (FrequencyNoise("electric OU",abs(p.electric_hz_per_V_m)*p.electric_rms_V_m,p.electric_tau_s),p.electric_rho),
            (FrequencyNoise("laser OU",p.laser_rms_hz,p.laser_tau_s),p.laser_rho)]

def phase_covariance(t,p,echo=False):
    """Integrated stochastic phase covariance in rad^2 for two equal sites."""
    valid("t",t)
    cov=2*p.markov_rate_s*t*np.array([[1,p.markov_rho],[p.markov_rho,1.]])
    for noise,rho in noises(p):
        v=filter_variance(t,(noise,),echo)
        cov+=v*np.array([[1,rho],[rho,1.]])
    return cov

def coherence(t,p,encoding="active",echo=False,conditional=False,kind="single"):
    valid("time",t)
    if encoding not in ("active","storage"):raise ValueError("unknown encoding")
    if kind not in ("single","even","odd"):raise ValueError("unknown coherence")
    d={"single":np.array([1.,0.]),"even":np.array([1.,1.]),"odd":np.array([1.,-1.])}[kind]
    n=int(d@d);decay=rates(p)["effective"]
    # Unnormalized off-diagonal magnitude relative to initial magnitude.
    loss=TH.idle_loss_s*p.active_loss_scale if encoding=="active" and not conditional else 0.
    return math.exp(-n*(decay/2+loss)*t-.5*max(0.,float(d@phase_covariance(t,p,echo)@d)))

def one_e_time(p,encoding="active",echo=False,conditional=False,kind="single"):
    f=lambda t:coherence(t,p,encoding,echo,conditional,kind)-math.exp(-1)
    upper=1.
    while upper<1e8 and f(upper)>0:upper*=2
    return float(brentq(f,0,upper,xtol=1e-12)) if f(upper)<=0 else None

def dephasing_channel(cov):
    """Gaussian random local Z rotations with arbitrary PSD covariance."""
    cov=np.asarray(cov,float)
    if cov.shape!=(2,2) or not np.all(np.isfinite(cov)) or not np.allclose(cov,cov.T) or np.linalg.eigvalsh(cov).min()<-1e-10:
        raise ValueError("invalid phase covariance")
    states=np.array([[0,0],[0,1],[1,0],[1,1]],float)
    diff=states[:,None,:]-states[None,:,:]
    mult=np.exp(-.5*np.maximum(0,np.einsum("abi,ij,abj->ab",diff,cov,diff)))
    return np.diag(mult.ravel())

def ion_env(p):
    # EXP-045 applies local loss/relaxation: use zero phase rates there to
    # prevent double counting, add covariance explicitly below.
    rate=rates(p)["effective"];t1=1/rate
    ion=replace(TH,t1_s=t1,t1_low_s=min(TH.t1_low_s,t1),t1_high_s=max(TH.t1_high_s,t1),
                idle_loss_s=TH.idle_loss_s*p.active_loss_scale,
                driven_loss_s=TH.driven_loss_s*p.active_loss_scale,
                ms_loss_s=TH.ms_loss_s*p.active_loss_scale)
    heat=p.heating_th_300K*(p.ambient_K/300)**p.heating_temperature_exponent
    e=Environment(trap_hz=p.trap_hz,heating_th_quanta_s=heat,nbar=thermal_nbar(p.mode_temperature_K,p.trap_hz),
        slow_frequency_hz=0.,ou_frequency_hz=0.,pure_dephasing_s=0.,angle_error_fraction=p.angle_error_fraction,
        ms_detuning_hz=p.ms_detuning_hz)
    return ion,e

def x_channel(p,order=9):
    """Finite constant-detuning pulse averaged by Gauss-Hermite quadrature.
    Uses variance of average frequency during the pulse; not a full driven OU
    trajectory. Independent white dephasing and relaxation applied afterward.
    """
    ion,e=ion_env(p);t=ion.pi_s
    var=sum(filter_variance(t,(n,)) for n,_ in noises(p))
    sigma=math.sqrt(max(0.,var))/(2*math.pi*t)
    offset=p.magnetic_hz_per_uT*p.magnetic_bias_uT
    nodes,weights=hermgauss(order)
    u=np.zeros((4,4),complex)
    for a,w in zip(nodes,weights):
        v=math.pi*(1+p.angle_error_fraction)*X+2*math.pi*t*(offset+math.sqrt(2)*sigma*a)*Z
        theta=math.sqrt(float(np.trace(v@v).real/2))
        q=math.cos(theta/2)*I-1j*(math.sin(theta/2)/theta if theta else .5)*v
        u+=w/math.sqrt(math.pi)*unitary(q)
    return local_noise(ion,replace(e,pure_dephasing_s=p.markov_rate_s),t,ion.driven_loss_s)@u

def two_gate(p):
    ion,e=ion_env(p);ch,t,motion=ms_channel(ion,e,ion.pi_s)
    # post-pulse correlated Gaussian phase, static bias, and residual ZZ
    # spectator interaction, all sensitivity channels rather than hardware.
    z=2*math.pi*p.magnetic_bias_uT*p.magnetic_hz_per_uT*t
    bias=np.diag(np.exp(-.5j*z*np.array([2,0,0,-2])))
    zz=np.kron(Z,Z)
    cross=math.cos(p.crosstalk_rad/2)*np.eye(4)-1j*math.sin(p.crosstalk_rad/2)*zz
    out=unitary(cross@bias)@dephasing_channel(phase_covariance(t,p))@ch
    return out,t,motion

def simultaneous(p):
    # Local X pulses with slow phase noise during drive averaged separately;
    # extra common-mode Z rotation is NOT added (avoids counting it twice).
    # Residual spectator ZZ and one-sided assignment disturbance proxy.
    ch=local_pair_channel(x_channel(p),x_channel(p))
    zz=np.kron(Z,Z)
    cross=math.cos(p.crosstalk_rad/2)*np.eye(4)-1j*math.sin(p.crosstalk_rad/2)*zz
    d=dephasing_channel(np.diag([0.,-2*math.log(max(p.spectator_contrast,1e-300))]))
    return avg_metrics(np.kron(X,X),d@unitary(cross)@ch)

def repeated_phase(p,t,segments):
    if isinstance(segments,bool) or not isinstance(segments,int) or segments<1:raise ValueError("segments must be positive integer")
    valid("segment time",t)
    continuous=phase_covariance(t*segments,p)
    reset=segments*phase_covariance(t,p)
    # Effective white model matched at one segment, not at all times.
    return {"persistent_variance":float(continuous[0,0]),"resampled_variance":float(reset[0,0]),
            "persistent_even_variance":float(np.ones(2)@continuous@np.ones(2)),
            "persistent_odd_variance":float(np.array([1,-1])@continuous@np.array([1,-1])),
            "persistent_phase_contrast":math.exp(-float(continuous[0,0])/2),
            "resampled_phase_contrast":math.exp(-float(reset[0,0])/2)}

def evaluate(p):
    ion,e=ion_env(p);x=avg_metrics(X,x_channel(p));ch,t,motion=two_gate(p);m=avg_metrics(TARGET,ch)
    bell=TARGET[:,0];r=(ch@np.diag([1.,0,0,0]).ravel()).reshape(4,4)
    bell_f=float(np.vdot(bell,r@bell).real)
    _,tt,tr=transport(ion,e)
    # transport Gaussian contrast from phase covariance during full transport,
    # including recooling. EXP-045's phase-corrected channel includes cooling
    # loss and damping, but no stochastic field phase in ion_env.
    contrast=math.exp(-phase_covariance(tt,p)[0,0]/2)
    sur=tr["phase_corrected"]["survival"]
    f=tr["phase_corrected"]["unconditional_fidelity"]
    # For identity amplitude damping, contribution of offdiagonal terms to
    # average fidelity = survival*coherence/3.
    correction=sur*math.exp(-rates(p)["effective"]*tt/2)*e.cooling_contrast*(1-contrast)/3
    return {"intrinsic_T1_s":1/rates(p)["intrinsic"],"effective_T1_s":ion.t1_s,
      "active_ramsey_s":one_e_time(p),"active_echo_s":one_e_time(p,echo=True),
      "storage_ramsey_s":one_e_time(p,"storage"),"storage_echo_s":one_e_time(p,"storage",True),
      "active_conditional_ramsey_s":one_e_time(p,conditional=True),
      "even_storage_ramsey_s":one_e_time(p,"storage",kind="even"),
      "odd_storage_ramsey_s":one_e_time(p,"storage",kind="odd"),
      "X_Favg":x["unconditional_fidelity"],"X_survival":x["survival"],"X_conditional":x["conditional_fidelity"],
      "MS_Favg":m["unconditional_fidelity"],"MS_survival":m["survival"],"MS_conditional":m["conditional_fidelity"],
      "MS_bell_fidelity":bell_f,"MS_duration_s":t,"simultaneous_X_Favg":simultaneous(p)["unconditional_fidelity"],
      "heating_quanta_s":e.heating_th_quanta_s,"mode_nbar":e.nbar,"eta_rms_heated":motion["eta_rms_heated"],
      "ld_screen_pass":motion["eta_rms_below_0p3"],"transport_corrected_Favg":float(f-correction),
      "transport_overhead_s":tt,"nbar_after_recooling":tr["nbar_after_recooling"]}

# Uniform bounded illustrative input space, no fitted distributions.
BOUNDS={
 "half_life_s":(1100.,2000.),"ambient_K":(250.,350.),"mode_temperature_K":(8e-6,40e-6),
 "magnetic_bias_uT":(-5.,5.),"magnetic_rms_uT":(.1,5.),"magnetic_hz_per_uT":(.1,3.),
 "magnetic_rho":(-.5,1.),"electric_rms_V_m":(.1,5.),"electric_hz_per_V_m":(.05,1.),
 "electric_tau_s":(.01,.2),"electric_rho":(-.5,1.),"laser_rms_hz":(.05,2.),
 "laser_tau_s":(.02,1.),"laser_rho":(.5,1.),"markov_rate_s":(.01,.5),"markov_rho":(-.5,1.),
 "magnetic_relaxation_weight":(0.,.2),"thermal_relaxation_weight":(0.,1.),
 "heating_th_300K":(1.,50.),"heating_temperature_exponent":(.5,2.),
 "trap_hz":(.8e6,1.2e6),"ms_detuning_hz":(-5.,5.),"angle_error_fraction":(-.04,.04),
 "crosstalk_rad":(-.15,.15),"spectator_contrast":(.95,1.),"active_loss_scale":(.5,2.)}
METRICS=("effective_T1_s","active_ramsey_s","active_echo_s","storage_ramsey_s","storage_echo_s",
         "even_storage_ramsey_s","odd_storage_ramsey_s","X_Favg","MS_Favg","MS_survival",
         "MS_bell_fidelity","simultaneous_X_Favg","transport_corrected_Favg","heating_quanta_s","nbar_after_recooling")

def samples_lhs(n,seed):
    if isinstance(n,bool) or not isinstance(n,int) or n<2:raise ValueError("samples must be integer >=2")
    if isinstance(seed,bool) or not isinstance(seed,int) or seed<0:raise ValueError("seed must be nonnegative integer")
    rng=np.random.default_rng(seed);columns={}
    for key,(lo,hi) in BOUNDS.items():
        columns[key]=lo+(hi-lo)*(rng.permutation(n)+rng.random(n))/n
    return [Settings(**{key:float(v[i]) for key,v in columns.items()}) for i in range(n)]

def summarize(rows):
    out={}
    for k in METRICS:
        a=np.array([r[k] for r in rows],float)
        q=np.quantile(a,[.05,.5,.95])
        out[k]={"minimum":float(a.min()),"p05":float(q[0]),"median":float(q[1]),
                "p95":float(q[2]),"maximum":float(a.max()),"mean":float(a.mean()),
                "sample_index_min":int(a.argmin()),"sample_index_max":int(a.argmax())}
    return out

def sensitivity(rows):
    result=[]
    for metric in METRICS:
        y=np.array([r[metric] for r in rows])
        for name in BOUNDS:
            x=np.array([r[name] for r in rows])
            rho=float(spearmanr(x,y).statistic) if np.ptp(x)>0 and np.ptp(y)>0 else None
            result.append({"metric":metric,"input":name,"spearman_rho":rho})
    return result

def write_csv(path,rows):
    with path.open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def run(output_dir=Path("results/EXP-046"),samples=256,seed=229):
    configs=samples_lhs(samples,seed);dest=Path(output_dir);dest.mkdir(parents=True,exist_ok=True)
    p=Settings();base=evaluate(p)
    cases={"nominal":p,"uncorrelated":replace(p,magnetic_rho=0,electric_rho=0,laser_rho=0,markov_rho=0),
      "fully_common":replace(p,magnetic_rho=1,electric_rho=1,laser_rho=1,markov_rho=1),
      "quiet":replace(p,magnetic_rms_uT=.1,electric_rms_V_m=.1,laser_rms_hz=.05,markov_rate_s=.01,
          heating_th_300K=1.,angle_error_fraction=.001,ms_detuning_hz=.1,crosstalk_rad=.001),
      "named_stress":replace(p,ambient_K=350,mode_temperature_K=40e-6,magnetic_bias_uT=5,
          magnetic_rms_uT=5,magnetic_hz_per_uT=3,electric_rms_V_m=5,electric_hz_per_V_m=1,
          laser_rms_hz=2,markov_rate_s=.5,heating_th_300K=50,ms_detuning_hz=5,angle_error_fraction=.04,
          crosstalk_rad=.15,spectator_contrast=.95,active_loss_scale=2)}
    cases_out={k:{"settings":asdict(v),"metrics":base if k=="nominal" else evaluate(v)} for k,v in cases.items()}
    rows=[{"sample":i,**asdict(c),**evaluate(c)} for i,c in enumerate(configs)]
    stats=summarize(rows);sens=sensitivity(rows)
    # Both extremes of each uncertain input at all other nominal values.
    oat=[]
    for name,(lo,hi) in BOUNDS.items():
        for direction,value in (("low",lo),("high",hi)):
            oat.append({"input":name,"endpoint":direction,"value":value,**evaluate(replace(p,**{name:value}))})
    long=[]
    for t in (0.,.001,.01,.1,.3,1.,3.,10.,100.,600.,1740.,3600.,7200.):
        for enc in ("active","storage"):
            for echo in (False,True):
                long.append({"time_s":t,"encoding":enc,"echo":echo,
                  "single":coherence(t,p,enc,echo),"single_conditional":coherence(t,p,enc,echo,True),
                  "even":coherence(t,p,enc,echo,kind="even"),"odd":coherence(t,p,enc,echo,kind="odd"),
                  "isomer_population":math.exp(-t*(rates(p)["effective"]+(TH.idle_loss_s*p.active_loss_scale if enc=="active" else 0)))})
    persistent=[{"segments":n,"segment_s":.01,**repeated_phase(p,.01,n)} for n in (1,2,4,8,16,32,64,128)]
    valid_rows=[r for r in rows if r["ld_screen_pass"]]
    summary={"species":SPECIES,"encoding":ENCODING,"status":"theoretical sensitivity only; no calibrated environmental coefficients",
             "nominal":base,"cases":cases_out,"bounds":BOUNDS,"seed":seed,"samples":samples,
             "quantiles_all_samples":stats,"ld_screen_pass_fraction":len(valid_rows)/samples,
             "quantiles_ld_screened":summarize(valid_rows) if valid_rows else None,
             "illustrative_joint_yield_all_samples":sum(r["X_Favg"]>=.95 and r["MS_Favg"]>=.9 and r["ld_screen_pass"] for r in rows)/samples,
             "yield_thresholds":{"X_Favg":.95,"MS_Favg":.9,"eta_rms_heated_below":.3},
             "persistent_phase":persistent}
    (dest/"environment_summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False),encoding="utf-8")
    for filename,data in (("uncertainty_samples.csv",rows),("rank_sensitivity.csv",sens),
                          ("one_at_a_time.csv",oat),("long_duration_coherence.csv",long),
                          ("persistent_phase.csv",persistent)):
        write_csv(dest/filename,data)
    print("EXP-046: 229Th3+ correlated environmental noise and uncertainty")
    print("Hypothetical field/temperature coefficients; no measured device claim.")
    for k in ("effective_T1_s","active_ramsey_s","active_echo_s","storage_ramsey_s","storage_echo_s","X_Favg","MS_Favg","MS_survival","transport_corrected_Favg"):
        s=stats[k];print(f"{k:28s} nominal={base[k]:.6g} sampled p05/median/p95={s['p05']:.6g}/{s['median']:.6g}/{s['p95']:.6g}")
    print(f"LD screen passed: {len(valid_rows)}/{samples}; illustrative joint yield={summary['illustrative_joint_yield_all_samples']:.3%}")
    print("Fully common / independent odd storage Ramsey:",
          cases_out["fully_common"]["metrics"]["odd_storage_ramsey_s"],cases_out["uncorrelated"]["metrics"]["odd_storage_ramsey_s"])
    print("Worst values are sampled extrema only, not certified device bounds.")
    return summary

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir",type=Path,default=Path("results/EXP-046"))
    parser.add_argument("--samples",type=int,default=256)
    parser.add_argument("--seed",type=int,default=229)
    args=parser.parse_args();run(args.output_dir,args.samples,args.seed)
