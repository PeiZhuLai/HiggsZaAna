"""Are the events of an MLNanoAOD file (official MiniAOD) in the private 2016preVFP NanoAOD of KNU?
    python3 check_private_nano_match.py <MLNanoAOD file> <PD__Run2016X__tag prefix of the private files>"""
import subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor as T
import awkward as ak, numpy as np, uproot
H = "root://cluster142.knu.ac.kr/"; D = "/store/user/jaebak/nano/2016APV/data"
u = uproot.open(sys.argv[1])["Events"].arrays(["run", "luminosityBlock", "event", "MLPhoton_eta", "MLPhoton_phi", "MLPhoton_pt"])
L = set(zip(u.run.tolist(), u.luminosityBlock.tolist())); print("MLNanoAOD events", len(u), "lumis", len(L), "runs", sorted(set(u.run.tolist())))
fs = [f for f in subprocess.run(["xrdfs", H, "ls", D], capture_output=True, text=True).stdout.split() if f.split("/")[-1].startswith(sys.argv[2])]
def lum(f):
    with uproot.open(H + "/" + f) as h: a = h["LuminosityBlocks"].arrays(["run", "luminosityBlock"], library="np")
    return f, L & set(zip(a["run"].tolist(), a["luminosityBlock"].tolist()))
t = time.time(); hit = [(f, x) for f, x in T(6).map(lum, fs) if x]; print("private files", len(fs), "with these lumis", len(hit), "%.0f s" % (time.time() - t)); cov = set().union(*[x for _, x in hit]) if hit else set()
print("lumis found", len(cov), "of", len(L)); seen = {}
for f, x in hit:
    with uproot.open(H + "/" + f) as h: a = h["Events"].arrays(["run", "luminosityBlock", "event", "Photon_pt", "Photon_eta", "Photon_phi"])
    k = {e: i for i, e in enumerate(zip(a.run.tolist(), a.luminosityBlock.tolist(), a.event.tolist()))}
    i = np.array([k.get(e, -1) for e in zip(u.run.tolist(), u.luminosityBlock.tolist(), u.event.tolist())]); q = i >= 0
    m, p = u[q], a[i[q]]; c = ak.cartesian([p.Photon_eta, m.MLPhoton_eta], nested=True); g = ak.cartesian([p.Photon_phi, m.MLPhoton_phi], nested=True)
    dr = np.sqrt((c["0"] - c["1"]) ** 2 + ((g["0"] - g["1"] + np.pi) % (2 * np.pi) - np.pi) ** 2); s = (abs(p.Photon_eta) < 1.44) & (p.Photon_pt > 15)
    near = ak.to_numpy(ak.fill_none(ak.flatten(ak.min(dr, axis=2)[s]), 9)); print(f.split("/")[-1], "events matched", q.sum(), "| barrel photons pT > 15 with an MLPhoton within 0.1: %.3f of %d" % (np.mean(near < .1), len(near)))
    seen.update({j: 1 for j in np.flatnonzero(q)})
print("matched in total", len(seen), "of", len(u))
