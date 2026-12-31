#!/usr/bin/env python3
"""Photon ID and electron-veto efficiency of the merged a -> gamma gamma, per reconstructed photon, against m_a.

Same question as the photon-ID study of the resolved analysis (AN-25-172 Sec. 4.3): do the scale factors, measured with
single photons, hold when the two photons overlap? There the efficiency was per event with >= 2 photons; the merged a gives
one reconstructed photon, so here it is per photon, and the reference is the single photon of H -> Z gamma.

Probe    : the barrel photon (pT > 10 GeV) closest to the generated a (or to the photon of H -> Z gamma), dR < 0.1,
           more than 0.4 away from the generated leptons of the Z. No ID in the denominator.
ID       : photon_selections.select_resolved_photons, the function of both taggers, tight working point.
Reference: reweighted to the (pT, |eta|) of the signal photons, so the difference is not from the kinematics.

    python3 scripts/phid_eff_merged.py run  <tag> <year> <out.npz> <nano file> [...]     # tag: mA_M0p5, ..., HZg
    python3 scripts/phid_eff_merged.py table <year> <dir with npz>                        # -> <dir>/phid_eff_<year>.json
"""
import glob
import json
import sys

import awkward as ak
import numpy as np

FLAGS = {"custom": "pass_phid_custom_tight", "hoe": "pass_ph_id_hoe", "chiso": "pass_ph_id_chiso", "hcaliso": "pass_ph_id_hcaliso",
         "sieie": "pass_phid_sieie_tight", "ecaliso": "pass_phid_PFECalIso_tight", "official": "pass_phid_official_tight", "eveto": "pass_ph_eveto"}
PT = np.array([10, 15, 20, 25, 30, 35, 40, 50, 70, 1000.])
ETA = np.array([0, 0.5, 1.0, 1.4442])


def dphi(a, b):
    return (a - b + np.pi) % (2 * np.pi) - np.pi


def run(tag, year, out, files):
    import uproot
    from higgs_dna.selections import photon_selections
    from higgs_dna.taggers.za_tagger_merged import DEFAULT_OPTIONS
    run3 = int(year[:4]) > 2020
    br = ["pt", "eta", "phi", "sieie", "electronVeto", "electronIdx", "isScEtaEB", "isScEtaEE", "r9"]
    br += ["hoe_PUcorr", "hcalPFClusterIso", "ecalPFClusterIso", "pfRelIso03_chg_quadratic", "pfRelIso03_all_quadratic", "superclusterEta"] if run3 else ["pfRelIso03_chg", "vidNestedWPBitmap"]
    rho = "Rho_fixedGridRhoFastjetAll" if run3 else "fixedGridRhoFastjetAll"
    rows, ngen, nacc = [], 0, 0
    for f in files:
        t = uproot.open(f, timeout=300)["Events"]
        old = run3 and "Photon_superclusterEta" not in t.keys()   # NanoAODv12: computed from the photon and the vertex
        g = ak.zip({k: t["GenPart_" + k].array() for k in ("pt", "eta", "phi", "pdgId", "genPartIdxMother")})
        m = ak.values_astype(g.genPartIdxMother, np.int64)
        mother = ak.where(m >= 0, g.pdgId[ak.where(m >= 0, m, 0)], 0)
        if tag.startswith("mA"):
            q = g[(mother == 9000005) & (g.pdgId == 22)]
            ok = ak.num(q) == 2
            q = ak.pad_none(q, 2)
            px, py, pz = (ak.sum(v, axis=1) for v in (q.pt * np.cos(q.phi), q.pt * np.sin(q.phi), q.pt * np.sinh(q.eta)))
            apt = np.hypot(px, py)
            aeta, aphi = np.arcsinh(pz / apt), np.arctan2(py, px)
        else:
            q = g[(mother == 25) & (g.pdgId == 22)]
            ok = ak.num(q) >= 1
            q = ak.firsts(q)
            apt, aeta, aphi = q.pt, q.eta, q.phi
        ok = ak.to_numpy(ok)
        apt, aeta, aphi = (ak.to_numpy(ak.fill_none(v, -99.)).astype(float) for v in (apt, aeta, aphi))
        ph = ak.zip({b: t["Photon_" + b].array() for b in br if not (old and b == "superclusterEta")})
        ph["pt_raw"] = ph.pt
        if run3:
            if old:
                from higgs_dna.tools.SC_eta import add_photon_SC_eta
                ph = add_photon_SC_eta(ph, ak.zip({x: t["PV_" + x].array() for x in "xyz"}))
            else:
                ph["ScEta"] = ph.superclusterEta
        # the shared function needs at least one photon per event; the electron overlap flag is not used here
        has = ak.to_numpy(ak.num(ph)) > 0
        idx = ak.Array(np.full((int(has.sum()), 1), -9))
        _, ph = photon_selections.select_resolved_photons(photons=ph[has], options=DEFAULT_OPTIONS["photons"], electrons=ak.zip({"Idx": idx}), rho=t[rho].array()[has], year=year[:4])
        lep = g[(mother == 23) & ((abs(g.pdgId) == 11) | (abs(g.pdgId) == 13) | (abs(g.pdgId) == 15))]
        far = ak.fill_none(ak.min(np.hypot(lep.eta - aeta, dphi(lep.phi, aphi)), axis=1) > 0.4, True)
        gen = ok & ak.to_numpy(far) & (apt > 10) & (abs(aeta) < 1.4442)
        n_gen_file = int(gen.sum())
        npu = t["Pileup_nTrueInt"].array(library="np")[has]
        gen, apt, aeta, aphi = gen[has], apt[has], aeta[has], aphi[has]
        dr = np.hypot(ph.eta - aeta, dphi(ph.phi, aphi))
        good = ph.isScEtaEB & (ph.pt > 10) & (dr < 0.1)
        ph, dr = ph[good], dr[good]
        n = ak.to_numpy(ak.num(ph))
        i = ak.argmin(dr, axis=1, keepdims=True)
        sel = gen & (n > 0)
        ngen, nacc = ngen + n_gen_file, nacc + sel.sum()
        b = ak.firsts(ph[i])[sel]
        rows.append({"pt": b.pt, "eta": abs(b.eta), "r9": b.r9, "nreco": n[sel], "genpt": apt[sel], "npu": npu[sel], **{k: b[v] for k, v in FLAGS.items()}})
        rows[-1] = {k: ak.to_numpy(v) for k, v in rows[-1].items()}
        print(tag, year, "events", t.num_entries, "gen in barrel", n_gen_file, "with reco photon", sel.sum(), flush=True)
    np.savez(out, ngen=ngen, nacc=nacc, **{k: np.concatenate([r[k] for r in rows]) for k in rows[0]})


def table(year, d):
    ref = np.load(f"{d}/HZg_{year}.npz")
    h = lambda s, w=None: np.histogram2d(s["pt"], s["eta"], bins=(PT, ETA), weights=w)[0]
    n0 = h(ref)
    res = {}
    print("sample      probes reco/gen >1reco | " + " ".join(k.rjust(15) for k in FLAGS))
    print("".ljust(38) + "| " + " ".join("eff  (diff %)".rjust(15) for _ in FLAGS))
    tags = sorted((f.split("/")[-1].rsplit("_" + year, 1)[0] for f in glob.glob(f"{d}/mA_*_{year}.npz")), key=lambda x: float(x[4:].replace("p", ".")))
    for tag in ["HZg"] + tags:
        s = np.load(f"{d}/{tag}_{year}.npz")
        n1 = h(s)
        use = n0 > 20
        w = np.where(use, n1, 0) / n1.sum()
        r = {"n": int(len(s["pt"])), "reco_eff": float(s["nacc"] / s["ngen"]), "multi": float((s["nreco"] > 1).mean()), "covered": float(w.sum())}
        line = f"{tag:9s} {r['n']:8d} {r['reco_eff']:7.3f} {r['multi']:6.3f}   | "
        for k in FLAGS:
            e1 = h(s, s[k].astype(float))
            p0 = np.where(use, h(ref, ref[k].astype(float)) / np.maximum(n0, 1), 0)
            eff = float(e1[use].sum() / n1[use].sum())
            exp = float((w * p0).sum() / w.sum())
            err = float(np.sqrt(eff * (1 - eff) / n1[use].sum() + (w**2 * p0 * (1 - p0) / np.maximum(n0, 1)).sum() / w.sum()**2))
            r[k] = {"eff": eff, "single": exp, "diff": eff / exp - 1, "err": err / exp}
            line += f"{eff:.3f} ({100 * r[k]['diff']:+5.1f}) ".rjust(16)
        pb = [10, 15, 20, 30, 40, 1000]
        r["custom_vs_pt"] = []
        for lo, hi in zip(pb[:-1], pb[1:]):
            a, c = ((x["pt"] >= lo) & (x["pt"] < hi) for x in (s, ref))
            r["custom_vs_pt"].append([lo, hi, int(a.sum()), float(s["custom"][a].mean()), float(ref["custom"][c].mean())])
        res[tag] = r
        print(line)
    json.dump(res, open(f"{d}/phid_eff_{year}.json", "w"), indent=1)


if __name__ == "__main__":
    run(sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5:]) if sys.argv[1] == "run" else table(sys.argv[2], sys.argv[3])
