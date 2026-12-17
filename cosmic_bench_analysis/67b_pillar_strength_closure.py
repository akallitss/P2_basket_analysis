"""67b: closure of stage 67: known k injected on the real tracks, shift maps of det5 and det6 zone 1. Prints only."""
import sys,os; os.chdir(os.path.dirname(os.path.abspath(__file__))); __file__=os.path.abspath('67_pillar_strength.py'); sys.argv=['x']
src67=open('67_pillar_strength.py').read().split("_, t6 = chamber")[0]; exec(src67.replace("'67_pillar_strength'","'67b_closure'"))
V3=pmap.load_pillars(qa.MASK_GBR_V3B_FINAL); big=cKDTree(arr(V3,True)[:,:2]); far=lambda t:t[big.query(t[['X','Y']].to_numpy())[0]>6]
CE=arr(pmap.load_pillars(qa.MASK_GBR_CERN),False)[:,:2]; V=arr(V3,False)[:,:2]
d,i=cKDTree(CE).query(CE,k=5); print('CERN nn distances quantiles',np.percentile(d[:,1],[1,50,99]),np.percentile(d[:,4],[1,50,99]))
ph=CE%2.0; print('phase x',np.percentile(ph[:,0],[1,25,50,75,99]).round(3),'phase y',np.percentile(ph[:,1],[1,25,50,75,99]).round(3))
_,t5=chamber('det5_long1'); t5=far(t5); _,t6=chamber('det6_long1',True); t6=far(t6); t1=t6[t6.zone==1]
def grid(t,pts,S=.5,st=.25):
    g=np.arange(-1,1,st); return np.array([[strength(t,cKDTree(pts+[x,y]),.25,S,2)['k'] for x in g] for y in g])
for nm,t in (('det5',t5),('det6 z1',t1)):
    pts=CE if nm=='det5' else V
    K=grid(t,pts,st=1/3 if nm=='det5' else .25); print(nm,'k(shift y rows, x cols)\n',K.round(2),'mean',K.mean().round(3))
    for th in ((0,8),(8,90)): print('  angle',th,'k at drawn',{k:round(float(v),2) for k,v in strength(t[t.ang.between(*th)],cKDTree(pts),.25,.5,200).items() if k in('k','err')})
# pure-Monte-Carlo closure: inject a known k on the real tracks
for nm,t,pts in (('det5',t5,CE),('det6 z1',t1,V),('det6 z5',t6[t6.zone==5],V),('det6 z2',t6[t6.zone==2],V)):
    XY=t[['X','Y']].to_numpy(); C=cover(XY,cKDTree(pts),.25,None,spot(.25,.5)); mb=t.groupby('pad').found.transform(lambda f:1-f.mean()).to_numpy()
    for kt in (0,1,2):
        r=[]
        for _ in range(30):
            q=t.copy(); q['found']=rng.random(len(t))>mb*.97+kt*(1-mb*.97)*C; r.append(strength(q,cKDTree(pts),.25,.5,2)['k'])
        print('closure',nm,'true k',kt,'measured %.2f +- %.2f (one run)'%(np.mean(r),np.std(r)))
