#!/usr/bin/env python3
"""Regressor training packs from the dumped gun sample (continuous mass 0-1.5 GeV).

    python3 make_gun_packs.py <dir with ev_<chunk>.npz> <outbase> [--n 1200000]
Chunks are split by number, so files never cross sets: chunk % 10 == 0 val, == 5 test (kept
out of both packs, for eval_gun.py), the rest train. Clusters must hold > 0.9 of the
generated energy (otherwise one photon of the pair is missing and the label is wrong).
  <outbase>_v8a : a only, flat in ln(m/E) over 0.0008-0.06 (as v7c); log head
  <outbase>_v8b : a flat in mass as generated, m/E < 0.06, plus single photons whose training
                  label is a random mass in (-0.3, 0) GeV (domain continuation,
                  arXiv:2204.12313), with the same number per GeV as a -> gg just above 0.
                  moe_true stays 0 for them; the signed target is in `label`.
"""
import argparse
import glob
import os
import re

import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("indir"); ap.add_argument("outbase")
ap.add_argument("--n", type=int, default=1200000, help="cap on the training rows of each pack")
a = ap.parse_args()
LO, HI, NEG, NB = 0.0008, 0.06, 0.3, 40
rng = np.random.default_rng(1234)
fs = sorted(glob.glob(os.path.join(a.indir, "ev_*.npz")), key=lambda f: int(re.findall(r"\d+", os.path.basename(f))[0]))
KEYS = ("isa", "found", "m_gen", "e_gen", "energy", "c_eta")
M = {k: [] for k in KEYS + ("chunk", "row")}
for i, f in enumerate(fs):
    with np.load(f) as z:
        n = len(z["isa"])
        for k in KEYS:
            M[k].append(z[k])
    M["chunk"].append(np.full(n, i)); M["row"].append(np.arange(n))
M = {k: np.concatenate(v) for k, v in M.items()}
num = np.array([int(re.findall(r"\d+", os.path.basename(f))[0]) for f in fs])[M["chunk"]] % 10
isa = M["isa"].astype(bool)
clean = M["found"] & (M["energy"] > 0.9 * M["e_gen"])
moe = np.where(isa, M["m_gen"] / np.maximum(M["energy"], 1e-6), 0.0)
print(f"{len(fs)} chunks, {isa.sum()} a, {(~isa).sum()} photons; clean {clean[isa].mean():.3f} / {clean[~isa].mean():.3f}")


def write(tag, split, sel, label):
    o = np.lexsort((M["row"][sel], M["chunk"][sel])); sel, label = sel[o], label[o]
    img = np.empty((len(sel), 30, 30), np.float32)
    for c in np.unique(M["chunk"][sel]):
        q = np.flatnonzero(M["chunk"][sel] == c)
        with np.load(fs[c]) as z:
            img[q] = z["image"].reshape(-1, 30, 30)[M["row"][sel[q]]]
    d = f"{a.outbase}_{tag}"; os.makedirs(d, exist_ok=True)
    np.savez_compressed(f"{d}/regressor_{split}.npz", image=img, moe_true=moe[sel].astype(np.float32), label=label.astype(np.float32),
             eta=M["c_eta"][sel].astype(np.float32), energy=M["energy"][sel].astype(np.float32), m_gen=M["m_gen"][sel].astype(np.float32))
    print(f"{tag} {split}: {len(sel)} rows ({len(np.unique(sel))} unique, {(~isa[sel]).sum()} photons), "
          f"m/E label {label.min():.5f} .. {label.max():.5f}", flush=True)


for split, ch, cap in (("val", num == 0, a.n // 8), ("train", (num != 0) & (num != 5), a.n)):
    # v8a: same number in each ln(m/E) bin; thin bins repeat rows, at most 4 times
    p = np.flatnonzero(clean & isa & ch & (moe > LO) & (moe < HI))
    b = np.clip(((np.log(moe[p]) - np.log(LO)) / np.log(HI / LO) * NB).astype(int), 0, NB - 1)
    per = cap // NB; s = []
    for k in range(NB):
        q = p[b == k]
        s.append(rng.choice(q, per, replace=False) if len(q) >= per
                 else np.concatenate([np.repeat(q, min(per // len(q), 4)), rng.choice(q, per % len(q), replace=False)])
                 if per // len(q) < 4 else np.repeat(q, 4))
    s = np.concatenate(s); write("v8a", split, s, moe[s])
    # v8b
    p = np.flatnonzero(clean & isa & ch & (moe < HI))
    g = np.flatnonzero(clean & ~isa & ch)
    want = int(np.sum(M["m_gen"][p] < NEG))
    g = rng.choice(g, min(want, len(g)), replace=False)
    f = min(1.0, cap / (len(p) + len(g)))
    p, g = rng.choice(p, int(f * len(p)), replace=False), rng.choice(g, int(f * len(g)), replace=False)
    write("v8b", split, np.concatenate([p, g]),
          np.concatenate([moe[p], -NEG * rng.random(len(g)) / M["energy"][g]]))
