"""EXP-032: repeated syndrome measurements on 229Th3+ nuclear code blocks.

Exact Bayesian filter over accumulated Pauli syndrome/logical class,
evaluated using reproducible Monte Carlo records. Phenomenological, not
a physical syndrome-extraction circuit or demonstrated fault tolerance.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from dataclasses import asdict, dataclass, replace
from pathlib import Path

import numpy as np

from .exp013_three_level import ELECTRONIC_7S_LIFETIME_S, PI_PULSE_DURATION_S
from .exp018_coherence import NUCLEAR_T1_S
from .exp019_storage import Rates
from .exp021_sidebands import integer, nonnegative
from .exp024_receiver import probability
from .exp025_teleportation import Memory, memory_factors, idle_channel, choi, bell_weights
from .exp030_purification import Purification, weights
from .exp031_encoded_handoff import (
    CODES, Noise, physical_observation, mask_distribution, syndrome_kernel,
    inherited_physical,
)

SPECIES = "229Th3+"
ENCODING = "|0>=229gTh3+; |1>=229mTh3+ (nuclear ground/isomer)"
CONTROL_LOSS_RATE = 1 / ELECTRONIC_7S_LIFETIME_S


@dataclass(frozen=True)
class Cycle:
    code: str = "five"
    rounds: int = 10
    round_s: float = .020
    manifold: str = "storage"
    nuclear_decay_s_inv: float = 1 / NUCLEAR_T1_S
    pure_dephasing_s_inv: float = .1
    storage_loss_s_inv: float = Rates().storage_loss_s
    control_loss_s_inv: float = CONTROL_LOSS_RATE
    extra_erasure_probability: float = .001
    flag_efficiency: float = .98
    false_flag_probability: float = .001
    syndrome_bit_error: float = .04
    syndrome_data_depolarization: float = .002
    logical_output_depolarization: float = .001
    flag_limit: int | None = None

    def __post_init__(self):
        if self.code not in CODES:
            raise ValueError("unknown code")
        integer("rounds", self.rounds, 1)
        if not math.isfinite(self.round_s) or self.round_s <= 0:
            raise ValueError("round duration must be positive and finite")
        if self.manifold not in ("storage", "control"):
            raise ValueError("unknown electronic manifold")
        for k in ("nuclear_decay_s_inv", "pure_dephasing_s_inv", "storage_loss_s_inv", "control_loss_s_inv"):
            nonnegative(k, getattr(self, k))
        for k in ("extra_erasure_probability", "flag_efficiency", "false_flag_probability",
                  "syndrome_bit_error", "syndrome_data_depolarization", "logical_output_depolarization"):
            probability(k, getattr(self, k))
        if self.flag_limit is not None:
            integer("flag limit", self.flag_limit, 0)
            if self.flag_limit > CODES[self.code].n:
                raise ValueError("flag limit exceeds block size")

    @property
    def max_flags(self):
        return CODES[self.code].distance - 1 if self.flag_limit is None else self.flag_limit

    @property
    def electronic_loss_rate(self):
        return self.storage_loss_s_inv if self.manifold == "storage" else self.control_loss_s_inv


def xor_convolve(a, b):
    """Convolution on binary Pauli/syndrome labels; supports batched a."""
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    if a.ndim < 1 or b.shape != (a.shape[-1],) or a.shape[-1] == 0 or a.shape[-1] & (a.shape[-1]-1):
        raise ValueError("matching power-of-two label arrays required")
    k = np.arange(len(b))
    return a @ b[k[:, None] ^ k]


def cycle_noise(config=Cycle(), handoff=None):
    """Th-229 memory channel Pauli-twirled, then optional initial handoff.

    Handoff is a separate inherited channel before the first storage
    interval. Independent losses combine as a union, not a sum.
    """
    memory = Memory(config.nuclear_decay_s_inv, config.pure_dephasing_s_inv)
    b, c = memory_factors(memory, config.round_s)
    w = bell_weights(choi(lambda rho: idle_channel(rho, b, c)))
    e = -math.expm1(-config.electronic_loss_rate * config.round_s)
    e = 1 - (1-e)*(1-config.extra_erasure_probability)
    if handoff is not None:
        w = xor_convolve(w, weights(handoff["pauli"]))
        h = handoff["erasure_probability"]
        probability("handoff erasure", h)
        e = 1 - (1-e)*(1-h)
    return Noise(tuple(w), e, config.flag_efficiency, config.false_flag_probability,
                 config.syndrome_bit_error, config.syndrome_data_depolarization,
                 config.logical_output_depolarization)


def transitions(config, noise):
    """Joint P(flag mask, incremental syndrome and logical Pauli class)."""
    c = CODES[config.code]
    observed = physical_observation(noise, c.n > 1)
    table = np.stack([mask_distribution(config.code, observed, mask).ravel()
                      for mask in range(1 << c.n)])
    if not np.isclose(table.sum(), 1, atol=1e-11):
        raise RuntimeError("transition normalization failed")
    return table


def likelihoods(config):
    """P(observed syndrome | accumulated hidden syndrome, logical label)."""
    r = len(CODES[config.code].stabilizers)
    return np.repeat(syndrome_kernel(r, config.syndrome_bit_error).T, 4, axis=1)


def update(prior, increment, observation_likelihood):
    """One normalized Bayesian update; impossibility is an explicit error."""
    posterior = xor_convolve(prior, increment) * observation_likelihood
    norm = posterior.sum(axis=-1, keepdims=True)
    if np.any(norm <= 0):
        raise ValueError("impossible syndrome/flag record")
    return posterior / norm


def decode(posterior):
    """Maximize logical identity first, then syndrome success conditional on it."""
    p = np.asarray(posterior, float)
    if p.ndim != 2 or p.shape[1] % 4:
        raise ValueError("expected batch of syndrome/logical probabilities")
    p = p.reshape(len(p), -1, 4)
    logical = p.sum(axis=1).argmax(axis=1)
    syndrome = p[np.arange(len(p)), :, logical].argmax(axis=1)
    return 4*syndrome + logical


def filter_record(config, records, handoff=None, temporal=True):
    """Deterministic filter for a supplied [(flag mask, syndrome), ...] record.

    Snapshot ignores earlier precise flags/syndromes, but conditions on
    survival of the same flag threshold in earlier rounds.
    """
    if len(records) > config.rounds:
        raise ValueError("record longer than configured run")
    normal = transitions(config, cycle_noise(config))
    first = transitions(config, cycle_noise(config, handoff)) if handoff is not None else normal
    good = np.array([i.bit_count() <= config.max_flags for i in range(len(normal))])
    lk = likelihoods(config)
    posterior = prior = np.eye(1, normal.shape[1])[0]
    for t, (mask, obs) in enumerate(records):
        integer("mask", mask, 0)
        integer("syndrome", obs, 0)
        if mask >= len(normal) or obs >= len(lk):
            raise ValueError("record label outside code")
        if not good[mask]:
            return None
        trans = first if t == 0 else normal
        posterior = update(posterior if temporal else prior, trans[mask], lk[obs])
        accepted = trans[good].sum(axis=0)
        prior = xor_convolve(prior, accepted)
        prior /= prior.sum()
    return posterior


def summarize(residual, attempted, ready):
    """Residual classes for accepted trajectories, zero credit for aborts."""
    n = len(residual)
    counts = np.bincount(residual % 4, minlength=4)
    e = int(n-counts[0])
    strict = int(np.count_nonzero(residual == 0))
    p = e/n if n else None
    se = math.sqrt(p*(1-p)/n) if n else None
    return {
        "accepted_probability": n/attempted,
        "conditional_logical_error": p,
        "logical_error_mc_se": se,
        "logical_pauli_weights": (counts/n).tolist() if n else None,
        "conditional_entanglement_fidelity": 1-p if n else None,
        "conditional_average_fidelity": 1-2*p/3 if n else None,
        "residual_syndrome_given_accept": float(np.mean(residual//4 != 0)) if n else None,
        "strict_success_probability": strict/attempted,
        "unconditional_average_fidelity": (n+2*int(counts[0]))/(3*attempted),
        "overall_average_fidelity_with_resource": ready*(n+2*int(counts[0]))/(3*attempted),
    }


def simulate(config=Cycle(), runs=8000, seed=3201, handoff=None):
    """Sample physical error/flag records; compare two decoders on same records.

    No recovery gate applied between rounds: accumulated errors and frame
    labels are tracked, then one final virtual recovery and ideal decoding.
    Output depolarization is applied once, after final recovery.
    """
    integer("runs", runs, 1)
    integer("seed", seed, 0)
    c = CODES[config.code]
    normal = transitions(config, cycle_noise(config))
    first = transitions(config, cycle_noise(config, handoff)) if handoff is not None else normal
    nmask, nstate = normal.shape
    good = np.array([m.bit_count() <= config.max_flags for m in range(nmask)])
    lk = likelihoods(config)
    ready = 1. if handoff is None else float(np.asarray(handoff["distribution"])[c.n:].sum())
    ready = min(1., max(0., ready))
    rng = np.random.default_rng(seed)
    posterior = np.zeros((runs, nstate))
    posterior[:, 0] = 1
    prior = posterior[0].copy()
    hidden = np.zeros(runs, dtype=np.int64)
    active = np.ones(runs, dtype=bool)
    rows = []
    delta = np.arange(nstate)
    indices = delta[:, None] ^ delta
    for t in range(config.rounds):
        trans = first if t == 0 else normal
        draw = rng.choice(nmask*nstate, size=runs, p=trans.ravel()/trans.sum())
        mask = draw//nstate
        hidden ^= draw % nstate
        bits = (rng.random((runs, len(c.stabilizers))) < config.syndrome_bit_error) @ (1 << np.arange(len(c.stabilizers)))
        obs = hidden//4 ^ bits
        active &= good[mask]
        ids = np.flatnonzero(active)
        snap = np.empty((len(ids), nstate))
        # Group by latest mask, applying the same exact XOR transition.
        for m in np.unique(mask[ids]):
            pos = np.flatnonzero(mask[ids] == m)
            ids_m = ids[pos]
            kernel = trans[m][indices]
            a = (posterior[ids_m] @ kernel)*lk[obs[ids_m]]
            b = (prior @ kernel)[None, :]*lk[obs[ids_m]]
            posterior[ids_m] = a/a.sum(axis=1, keepdims=True)
            snap[pos] = b/b.sum(axis=1, keepdims=True)
        # Independently draw terminal overhead for each reported stopping time.
        # It is shared across decoders and not fed back into later rounds.
        terminal = np.zeros(len(ids), dtype=np.int64)
        if c.n > 1:
            terminal = np.where(rng.random(len(ids)) < config.logical_output_depolarization,
                                rng.integers(0, 4, size=len(ids)), 0)
        rt = hidden[ids] ^ decode(posterior[ids]) ^ terminal if len(ids) else np.array([], dtype=int)
        rs = hidden[ids] ^ decode(snap) ^ terminal if len(ids) else np.array([], dtype=int)
        a = summarize(rt, runs, ready)
        b = summarize(rs, runs, ready)
        difference = (rs % 4 != 0).astype(float)-(rt % 4 != 0).astype(float)
        rows.append({"round": t+1, "elapsed_s": (t+1)*config.round_s,
                     "precommit_ready_probability": ready,
                     "postcommit_abort_probability": 1-len(ids)/runs,
                     "destination_accepted_probability": ready*len(ids)/runs,
                     "temporal": a, "snapshot": b,
                     "paired_logical_error_improvement": float(difference.mean()) if len(ids) else None,
                     "paired_improvement_mc_se": float(difference.std(ddof=1)/math.sqrt(len(ids))) if len(ids)>1 else None})
        prior = xor_convolve(prior, trans[good].sum(axis=0))
        if prior.sum() > 0:
            prior /= prior.sum()
        if not len(ids):
            # Remaining stopping times remain fully aborted; no resurrections.
            for k in range(t+1, config.rounds):
                rows.append({**rows[-1], "round": k+1, "elapsed_s": (k+1)*config.round_s})
            break
    return {"config": asdict(config), "runs": runs, "seed": seed,
            "initial_handoff_depth": None if handoff is None else handoff["depth"],
            "normal_cycle_noise": asdict(cycle_noise(config)),
            "first_cycle_noise": asdict(cycle_noise(config, handoff)),
            "rows": rows}


def run(output_dir=Path("results/EXP-032"), runs=8000, seed=3201):
    dest=Path(output_dir)
    dest.mkdir(parents=True, exist_ok=True)
    base=Cycle()
    p=Purification()
    initial=inherited_physical(p,2)
    cases={}
    configs={"storage_five": (base,None),
             "storage_uncoded": (replace(base,code="uncoded"),None),
             "storage_bit3": (replace(base,code="bit3"),None),
             "storage_phase3": (replace(base,code="phase3"),None),
             "control_five": (replace(base,manifold="control"),None),
             "handoff_depth2_five": (base,initial),
             "handoff_depth3_five": (base,inherited_physical(p,3)),
             "perfect_syndrome": (replace(base,syndrome_bit_error=0.),None),
             "weak_syndrome": (replace(base,syndrome_bit_error=.15),None),
             "slow_cycle": (replace(base,round_s=.100),None),
             "storage_loss_sensitivity": (replace(base,storage_loss_s_inv=.1),None)}
    print("EXP-032: 229Th3+ repeated nuclear-qubit syndrome cycles")
    print(f"Nuclear T1 anchor: {NUCLEAR_T1_S:.3f} s; 7S electronic lifetime benchmark: {ELECTRONIC_7S_LIFETIME_S:.3f} s")
    print(f"Reference EB pi-pulse benchmark: {1000*PI_PULSE_DURATION_S:.3f} ms; assumed cycle: {1000*base.round_s:.1f} ms")
    flat=[]
    for name,(cfg,h) in configs.items():
        result=simulate(cfg,runs,seed,h)
        cases[name]=result
        last=result["rows"][-1]
        print(f"{name:26s} accept={last['temporal']['accepted_probability']:.5f}; temporal error={last['temporal']['conditional_logical_error']}; snapshot error={last['snapshot']['conditional_logical_error']}; overall Favg={last['temporal']['overall_average_fidelity_with_resource']:.5f}")
        for row in result["rows"]:
            common={k:v for k,v in row.items() if k not in ("temporal","snapshot")}
            for decoder in ("temporal","snapshot"):
                flat.append({"case":name,"decoder":decoder,**common,**row[decoder]})
    with (dest/"cycle_comparison.csv").open("w",newline="",encoding="utf-8") as f:
        writer=csv.DictWriter(f,fieldnames=list(flat[0]))
        writer.writeheader();writer.writerows(flat)
    summary={"species":SPECIES,"encoding":ENCODING,"nuclear_T1_s":NUCLEAR_T1_S,
             "electronic_7S_lifetime_s":ELECTRONIC_7S_LIFETIME_S,
             "EB_pi_pulse_benchmark_s":PI_PULSE_DURATION_S,
             "status":"theoretical Pauli-twirled independent-noise sensitivity; ideal syndrome extraction with readout errors; no circuit-level fault-tolerance claim",
             "cases":cases}
    (dest/"temporal_qec_summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False),encoding="utf-8")
    print("Saved",dest)
    return summary


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir",type=Path,default=Path("results/EXP-032"))
    parser.add_argument("--runs",type=int,default=8000)
    parser.add_argument("--seed",type=int,default=3201)
    a=parser.parse_args()
    run(a.output_dir,a.runs,a.seed)
