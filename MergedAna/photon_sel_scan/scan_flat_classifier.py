import pyarrow.parquet as pq,numpy as np,glob,re
from concurrent.futures import ThreadPoolExecutor
B="/eos/cms/store/group/phys_susy/pelai/HZa_merged/"
src=open("/afs/cern.ch/work/p/pelai/HZa/HiggsZaAna/MergedAna/merged_p2root.py").read()
ROI={t:(float(a),float(b)) for t,a,b in re.findall(r'"(M\dp\d)":\s*\(([\d.]+),\s*([\d.]+)\)',src[src.index("_ROI_WINDOWS_BY_VER"):src.index("_ROI_WINDOWS_BY_VER")+900])} if "_ROI_WINDOWS_BY_VER = {" in src else {}
ROI={**{"M0p1":(.154,.947),"M0p3":(.226,.917),"M0p5":(.413,.821),"M0p7":(.583,.925),"M0p9":(.747,1.079),"M0p2":(.176,.887),"M0p4":(.326,.796),"M0p6":(.489,.878),"M0p8":(.666,.996)}}
ROI=dict(sorted(ROI.items()))
C=["Z_pt","Z_eta","Z_phi","Z_mass","MLPhoton_lead_pt","MLPhoton_lead_eta","MLPhoton_lead_phi","MLPhoton_lead_mass","MLPhoton_lead_diphotonScore","MLPhoton_lead_pfIsolation","pass_allcuts_merged_ML","n_photons_sel","pass_simu_or_dimu","pass_siel_or_diel","z_ee","z_mumu","Z_lead_lepton_pt","Z_sublead_lepton_pt"]
def p4(p,e,f,m): return np.stack([np.sqrt((p*np.cosh(e))**2+m*m),p*np.cos(f),p*np.sin(f),p*np.sinh(e)])
def rd(f,w=False):
    t=pq.read_table(f,columns=C+(["weight_central"] if w else [])).to_pandas()
    t=t[(t.MLPhoton_lead_pt>0)&(t.Z_mass>50)]
    v=p4(t.Z_pt,t.Z_eta,t.Z_phi,t.Z_mass)+p4(t.MLPhoton_lead_pt,t.MLPhoton_lead_eta,t.MLPhoton_lead_phi,t.MLPhoton_lead_mass)
    t["m"]=np.sqrt(np.maximum(v[0]**2-v[1]**2-v[2]**2-v[3]**2,0)); t["iso"]=t.MLPhoton_lead_pt*np.cosh(t.MLPhoton_lead_eta)*(1/t.MLPhoton_lead_pfIsolation.clip(lower=1e-6)-1)
    e=t.z_ee.astype(bool)&t.pass_siel_or_diel.astype(bool)&(t.Z_lead_lepton_pt>25)&(t.Z_sublead_lepton_pt>15); u=t.z_mumu.astype(bool)&t.pass_simu_or_dimu.astype(bool)&(t.Z_lead_lepton_pt>20)&(t.Z_sublead_lepton_pt>10)
    t["ev"]=e|u; return t[t.m.between(100,180)].reset_index(drop=True)
import pandas as pd
fs=sorted(glob.glob(B+"parquet_friend_lepclean/Data_2024_*/*/merged_nominal.parquet"))
with ThreadPoolExecutor(6) as ex: D=pd.concat(ex.map(rd,fs))
D=D[~D.m.between(115,135)]; print("data files",len(fs),"sideband rows",len(D),"check ev|flag",D[D.pass_allcuts_merged_ML==1].ev.mean().round(3))

cov={"DYGto2LG_10to100":1.3982,"DYJetsTo2E":1.8314,"DYJetsTo2Mu":1.2428,"DYJetsTo2Tau":1.0110}
M=[]
for k,c in cov.items():
    x=rd(glob.glob(f"{B}parquet_friend_ML_lepclean_covered/Bkg_{k}_2024/*_2024/merged_nominal.parquet")[0],True); x["w"]=x.weight_central*c; M.append(x)
M=pd.concat(M); print("MC rows",len(M))
def peak(m,w):
    h=np.histogram(m,bins=np.arange(100,181,1.),weights=w)[0]; g=np.exp(-.5*(np.arange(-9,10)/3.)**2); q=np.convolve(h,g,"same")/np.convolve(np.ones(len(h)),g,"same"); return 100.5+np.argmax(q)
ID=lambda t:t.n_photons_sel>=1; S5=lambda t:t.pass_allcuts_merged_ML==1; I=lambda t:t.iso<20
cuts={"none":lambda t:t.ev,"score>.5 no iso":S5,"score+iso (now)":lambda t:S5(t)&I(t),"iso":lambda t:t.ev&I(t),"ID":lambda t:t.ev&ID(t),"ID+iso":lambda t:t.ev&ID(t)&I(t),"ID+iso+s.1":lambda t:t.ev&ID(t)&I(t)&(t.MLPhoton_lead_diphotonScore>.1),"now+ID":lambda t:S5(t)&I(t)&ID(t)}

E=np.array([0,10,12,14,16,18,20,22,24,26,28,30,33,36,40,46,55,70,1e4])
def flat(a,eff):   # score threshold per pT bin with constant background efficiency (from MC)
    b=np.digitize(a.MLPhoton_lead_pt,E)-1; T=np.zeros(len(E)-1)
    for k in range(len(T)):
        q=a[b==k]; 
        if len(q)<30: T[k]=T[k-1]; continue
        o=np.argsort(-q.MLPhoton_lead_diphotonScore.values); c=np.cumsum(q.w.values[o]); T[k]=q.MLPhoton_lead_diphotonScore.values[o][min(np.searchsorted(c,eff*c[-1]),len(o)-1)]
    return lambda t:t.MLPhoton_lead_diphotonScore.values>T[np.digitize(t.MLPhoton_lead_pt,E)-1]
sel={"now":lambda t:S5(t)&I(t),"ID+iso":lambda t:t.ev&ID(t)&I(t)}
print("selection: peak GeV | S/sqrtB rel to now (data sidebands) | S | B")
for tag in ("M0p1","M0p2","M0p3","M0p4","M0p5","M0p6","M0p7","M0p8","M0p9"):
    sg=rd(f"{B}parquet_merged_DNA_lepclean_old/Sig_MC_MLNANO_all/mA_MLNANO_{tag}_2024/merged_nominal.parquet",True); r=lambda t:t.MLPhoton_lead_mass.between(*ROI[tag])
    base=lambda t:t.ev&ID(t)&I(t)&r(t); m0=M[base(M)]; c=dict((k,(lambda t,f=f:f(t)&r(t))) for k,f in sel.items())
    for e in (.5,.3,.15):
        f=flat(m0,e); c["ID+iso+flat%d%%"%(100*e)]=lambda t,f=f:base(t)&f(t)
    row=[]; ref=None
    for n,f in c.items():
        S=sg.weight_central[f(sg)&sg.m.between(120,130)].sum(); d=D.m[f(D)]; b=np.sqrt(((d>110)&(d<115)).sum()/5*((d>=135)&(d<145)).sum()/10)*10; z=S/np.sqrt(b); ref=ref or z; a=M[f(M)]
        row.append("%s: %.0f | %.2f | %.0f | %.0f"%(n,peak(a.m,a.w),z/ref,S,b))
    print(tag,"  ".join(row))
