import pickle,numpy as np,pandas as pd,xgboost as xgb
S,M,D,ROI=pickle.load(open("mbdt.pkl","rb")); mA={t:float(t[1:].replace("p",".")) for t in ROI}; rng=np.random.default_rng(1)
KIN=["ptg_m","etag","dRZg","dRmin","dRmax","ptH_m"]
SETS={"kin":KIN,"angles only (no pT)":["etag","dRZg","dRmin","dRmax","ptH_m"],"kin+ML scores":KIN+["sdi","smo","shad"]}
def X(d,f,h): x=d[f].copy(); x["param"]=(d.mML-h)/d.m; x["mA"]=h; return x
def peak(m,w):
    h=np.histogram(m,bins=np.arange(100,181,1.),weights=w)[0]; g=np.exp(-.5*(np.arange(-9,10)/3.)**2); return 100.5+np.argmax(np.convolve(h,g,"same")/np.convolve(np.ones(80),g,"same"))
def Z(sig,d): b=np.sqrt(((d>110)&(d<115)).sum()/5*((d>=135)&(d<145)).sum()/10)*10; return sig/np.sqrt(max(b,1)),b
P=M[M.pre&(M.w!=0)]; 
for name,f in SETS.items():
    B=[]; aucs=[]
    for k in (0,1):
        b=P[P.event%2==k]; b=b.iloc[rng.choice(len(b),min(300000,len(b)),replace=False)]; hb=rng.choice(list(mA.values()),len(b)); xs=[];ws=[]
        for t,s in S.items(): s=s[s.pre&(s.event%2==k)&(s.w>0)]; xs.append(X(s,f,mA[t])); ws.append(s.w/s.w.sum())
        wb=b.w.clip(lower=0); y=np.r_[np.ones(sum(map(len,xs))),np.zeros(len(b))]; w=np.r_[np.concatenate(ws)/9,wb/wb.sum()]*len(y)
        c=xgb.XGBClassifier(n_estimators=300,max_depth=4,learning_rate=.08,subsample=.8,min_child_weight=20,tree_method="hist",n_jobs=6); c.fit(pd.concat(xs+[X(b,f,hb)]),y,sample_weight=w); B.append(c)
    sc=lambda d,h:np.where(d.event%2==0,B[1].predict_proba(X(d,f,h))[:,1],B[0].predict_proba(X(d,f,h))[:,1])
    print("##",name); 
    for t in ("M0p1","M0p2","M0p3","M0p5","M0p7","M0p9"):
        lo,hi=ROI[t]; r=lambda d:d[(d.mML>lo)&(d.mML<hi)]; s,m,d=r(S[t]),r(M),r(D); z0,_=Z(s.w[s.now&s.m.between(120,130)].sum(),d.m[d.now])
        s,m,d=s[s.pre],m[m.pre],d[d.pre]; qs,qm,qd=[sc(x,mA[t]) for x in (s,m,d)]; o=np.argsort(-qm); cw=np.cumsum(m.w.values[o])/m.w.sum(); row=[]
        for e in (1,.5,.3,.2,.1,.05):
            th=qm[o][min(np.searchsorted(cw,e),len(o)-1)] if e<1 else -1; z,b=Z(s.w[(qs>th)&s.m.between(120,130)].sum(),d.m[qd>th]); k=qm>th; row.append("%d%%: %.2f pk%.0f"%(100*e,z/z0,peak(m.m[k],m.w[k])))
        print("  ",t,"now pk%.0f |"%peak(r(M).m[r(M).now],r(M).w[r(M).now])," ".join("%-15s"%x for x in row),flush=True)
