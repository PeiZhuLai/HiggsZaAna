"""clusters matched to the generated a: MLNanoAOD_v8b 2024 signal x official NanoAOD (gen), by event number

    python3 match_mlphoton_to_gen.py 0p4 <dir>     <dir>/nano.json: {mass: [NanoAOD urls]}; output <dir>/0p4.npz"""
import uproot,glob,sys,json,numpy as np,awkward as ak
from concurrent.futures import ThreadPoolExecutor as T
m=sys.argv[1]; S=sys.argv[2]+"/"; F=("eta","phi","pt","mass","massPF","ptPF","pfAddN","massEnergyRatio","diphotonScore")
def ml(p): return uproot.open(p)["Events"].arrays(["event"]+["MLPhoton_"+k for k in F])
def nano(p): return uproot.open(p,timeout=60)["Events"].arrays(["event","GenPart_pdgId","GenPart_pt","GenPart_eta","GenPart_phi","GenPart_genPartIdxMother","GenPart_mass"])
fs=json.load(open(S+"nano.json"))[m]
with T(6) as t:
    M=list(t.map(ml,sorted(glob.glob("/eos/cms/store/group/phys_susy/pelai/HZa_merged/MLNanoAOD_v8b/mA_M"+m+"/*.root")))); N=list(t.map(nano,fs))
M=ak.concatenate(M); N=ak.concatenate(N); assert len(np.unique(ak.to_numpy(M.event)))==len(M)
o=np.argsort(ak.to_numpy(M.event)); e=ak.to_numpy(M.event)[o]; n=ak.to_numpy(N.event); i=np.clip(np.searchsorted(e,n),0,len(e)-1); ok=e[i]==n; M=M[o[i[ok]]]; N=N[ok]
isa=np.abs(N.GenPart_pdgId)>1000000; g=ak.zip({k:N["GenPart_"+k][isa] for k in("pt","eta","phi")})
# daughters
par=N.GenPart_pdgId[ak.mask(N.GenPart_genPartIdxMother,N.GenPart_genPartIdxMother>=0)]; dau=(N.GenPart_pdgId==22)&ak.fill_none(abs(par)>1000000,False)
d=ak.zip({k:N["GenPart_"+k][dau] for k in("pt","eta","phi")}); g=g[:,-1:]; two=(ak.num(d)==2)&(ak.num(g)==1); print(m,"events",len(n),"matched",ok.mean().round(3),"two gen photons",float(ak.mean(two)))
M,g,d=M[two],g[two],d[two]; gp,ge,gf=(ak.to_numpy(ak.flatten(g[k])) for k in("pt","eta","phi")); q=(gp>10)&(abs(ge)<1.4); M=M[q];d=d[q];gp,ge,gf=gp[q],ge[q],gf[q]
w=lambda x:(x+np.pi)%(2*np.pi)-np.pi
r=np.sqrt((M.MLPhoton_eta-ge)**2+w(M.MLPhoton_phi-gf)**2); c=ak.zip({k:M["MLPhoton_"+k] for k in F})[r<.1]; j=ak.argmax(c.pt,axis=1,keepdims=True); c=ak.firsts(c[j]); has=~ak.to_numpy(ak.is_none(c)); c=c[has]; d=d[has]
de=ak.to_numpy(d.eta);dp=ak.to_numpy(d.phi)
np.savez(S+m+".npz",**{k:ak.to_numpy(c[k]) for k in F},pt_gen=gp[has],dr=np.hypot(de[:,0]-de[:,1],w(dp[:,0]-dp[:,1])),soft=ak.to_numpy(d.pt).min(1),nall=len(has))
print(m,"found",has.mean().round(3),"clusters",has.sum())
