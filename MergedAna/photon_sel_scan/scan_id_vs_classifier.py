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
cuts={"A":lambda t:(t.pass_allcuts_merged_ML==1)&(t.iso<20),
"ID":lambda t:t.ev&(t.n_photons_sel>=1),
"iso20":lambda t:t.ev&(t.iso<20),
"ID+iso20":lambda t:t.ev&(t.n_photons_sel>=1)&(t.iso<20),
"ID+iso10":lambda t:t.ev&(t.n_photons_sel>=1)&(t.iso<10),
"ID+iso20+s.1":lambda t:t.ev&(t.n_photons_sel>=1)&(t.iso<20)&(t.MLPhoton_lead_diphotonScore>.1),
"A+ID":lambda t:(t.pass_allcuts_merged_ML==1)&(t.iso<20)&(t.n_photons_sel>=1)}
print("%-6s"%"mA",*["%-21s"%k for k in cuts],"   (relZ | S | B)")
for tag,(lo,hi) in ROI.items():
    s=rd(f"{B}parquet_merged_DNA_lepclean_old/Sig_MC_MLNANO_all/mA_MLNANO_{tag}_2024/merged_nominal.parquet",True)
    r=lambda t:t.MLPhoton_lead_mass.between(lo,hi); ref=None; row=[]
    for n,f in cuts.items():
        S=s.weight_central[f(s)&r(s)&s.m.between(120,130)].sum(); d=D.m[f(D)&r(D)]; L=((d>110)&(d<115)).sum(); H=((d>=135)&(d<145)).sum(); b=np.sqrt(max(L/5,.1)*max(H/10,.1))*10
        z=S/np.sqrt(b); ref=ref or z; h=np.histogram(d,bins=np.arange(100,181,5))[0]; pk=100+5*np.argmax(h)
        row.append("%.2f|%4.0f|%6.0f|pk%d"%(z/ref,S,b,pk))
    print("%-6s"%tag,*["%-21s"%x for x in row])
