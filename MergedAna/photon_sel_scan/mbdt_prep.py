import sys,re
s=open("shape.py").read(); i=s.index('print("peak MC [GeV]'); s=s[:i]
s=s.replace('"Z_lead_lepton_pt","Z_sublead_lepton_pt"]','"Z_lead_lepton_pt","Z_sublead_lepton_pt","Z_lead_lepton_eta","Z_lead_lepton_phi","Z_sublead_lepton_eta","Z_sublead_lepton_phi","MLPhoton_lead_monophotonScore","MLPhoton_lead_hadronScore","event"]')
exec(s)
import pickle
sg={t:rd(f"{B}parquet_merged_DNA_lepclean_old/Sig_MC_MLNANO_all/mA_MLNANO_{t}_2024/merged_nominal.parquet",True) for t in ROI}
def feat(t):
    t=t.reset_index(drop=True); dphi=lambda a,b:np.abs((a-b+np.pi)%(2*np.pi)-np.pi)
    dr=lambda e1,f1,e2,f2:np.hypot(e1-e2,dphi(f1,f2)); g=(t.MLPhoton_lead_eta,t.MLPhoton_lead_phi)
    d1=dr(*g,t.Z_lead_lepton_eta,t.Z_lead_lepton_phi); d2=dr(*g,t.Z_sublead_lepton_eta,t.Z_sublead_lepton_phi)
    v=p4(t.Z_pt,t.Z_eta,t.Z_phi,t.Z_mass)+p4(t.MLPhoton_lead_pt,*g,t.MLPhoton_lead_mass)
    x=pd.DataFrame(dict(ptg_m=t.MLPhoton_lead_pt/t.m,etag=t.MLPhoton_lead_eta.abs(),dRZg=dr(*g,t.Z_eta,t.Z_phi),dRmin=np.minimum(d1,d2),dRmax=np.maximum(d1,d2),ptH_m=np.hypot(v[1],v[2])/t.m,mML=t.MLPhoton_lead_mass,sdi=t.MLPhoton_lead_diphotonScore,smo=t.MLPhoton_lead_monophotonScore,shad=t.MLPhoton_lead_hadronScore,pfiso=t.MLPhoton_lead_pfIsolation))
    x["m"]=t.m; x["event"]=t.event.astype("int64"); x["now"]=(t.pass_allcuts_merged_ML==1)&(t.iso<20); x["pre"]=t.ev&(t.n_photons_sel>=1); x["w"]=t.weight_central if "weight_central" in t else 1.; 
    return x[x.now|x.pre]
M["weight_central"]=M.w; pickle.dump(({k:feat(v) for k,v in sg.items()},feat(M),feat(D),ROI),open("mbdt.pkl","wb")); print("saved",len(M),len(D))
