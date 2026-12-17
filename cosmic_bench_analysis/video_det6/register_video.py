"""Register the det6 integration video to the pad frame (homography per frame: 4 walls + 5 big pillars; seeds picked by eye).
Needs opencv and the frames at 15 fps in <dir>/vv: ffmpeg -i det6-mesh-detouchement.mp4 -vf fps=15 <dir>/vv/f%03d.png
Usage: register_video.py <dir>; writes <dir>/reg.pkl {frame: (H pad mm -> pixel, score)}."""
import sys; T=sys.argv[1].rstrip('/')+'/'
import cv2,numpy as np,glob,pickle
from scipy.optimize import minimize
BP=np.array([[206.40,118.98],[312.39,180.36],[411.36,237.50],[339.74,331.97],[457.36,128.25]])
W=np.array([[111.25,26.18,579.71,136.42],[104.07,47.29,542.18,246.41],[92.98,66.49,484.44,346.41],[78.28,83.27,407.94,433.9]])
fs=sorted(glob.glob(T+'vv/f*.png')); G=[cv2.cvtColor(cv2.imread(f),cv2.COLOR_BGR2GRAY) for f in fs]; print(len(G),G[0].shape)
def proj(H,p): q=np.c_[p,np.ones(len(p))]@H.T; return q[:,:2]/q[:,2:], q[:,2]
LP=[np.c_[np.linspace(w[0],w[2],160),np.linspace(w[1],w[3],160)] for w in W]
def dark(g):   # dark thin lines / dots: black-hat
    g=cv2.GaussianBlur(g,(0,0),1); bh=cv2.morphologyEx(g,cv2.MORPH_BLACKHAT,cv2.getStructuringElement(cv2.MORPH_ELLIPSE,(19,19))).astype(np.float32); return np.minimum(bh,40)
def samp(D,p):
    x,y=p[:,0],p[:,1]; ok=(x>2)&(x<D.shape[1]-3)&(y>2)&(y<D.shape[0]-3); return cv2.remap(D,x.astype(np.float32)[None],y.astype(np.float32)[None],cv2.INTER_LINEAR)[0][ok],ok
def score(H,Ds):
    s=n=0
    for L in LP:
        v,ok=samp(Ds,proj(H,L)[0]); s+=v.sum(); n+=ok.sum()
    v,ok=samp(Ds,proj(H,BP)[0]); s+=25*v.sum(); n+=25*ok.sum()
    return s/max(n,60)
Cn=np.array([[110,26],[580,136],[408,434],[78,83]],float)
def refine(H,g):
    D=dark(g); c0=proj(H,Cn)[0]; best=H
    for sg,st in ((4,12),(2,5),(1,2)):
        Ds=cv2.GaussianBlur(D,(0,0),sg)
        f=lambda d:-score(cv2.getPerspectiveTransform(Cn.astype(np.float32),(c0+d.reshape(4,2)).astype(np.float32)),Ds)+1e-4*np.sum(d**2)/st
        sx=np.vstack([np.zeros(8),np.eye(8)*st]); r=minimize(f,np.zeros(8),method='Nelder-Mead',options=dict(initial_simplex=sx,maxiter=900,xatol=.05,fatol=1e-3)); c0=c0+r.x.reshape(4,2)
    H=cv2.getPerspectiveTransform(Cn.astype(np.float32),c0.astype(np.float32)); return H,score(H,cv2.GaussianBlur(D,(0,0),1))
# seed: 5 fps frame 10 = t 1.8 s = 15 fps frame 27 (0-based); 4 big pillars by eye
seed=27; pix=np.array([[551,68],[641,247],[851,144],[394,304]],np.float32); obj=BP[[1,2,3,4]].astype(np.float32)
H0=cv2.getPerspectiveTransform(obj,pix); H0,s=refine(H0,G[seed]); print('seed score',s)
orb=cv2.SIFT_create(6000) if hasattr(cv2,'SIFT_create') else cv2.ORB_create(6000)
KD=[orb.detectAndCompute(g,None) for g in G]
def step(a,b):
    m=cv2.BFMatcher(cv2.NORM_L2).knnMatch(KD[a][1],KD[b][1],k=2); m=[x for x,y in m if x.distance<.75*y.distance]
    if len(m)<15: return None
    H,q=cv2.findHomography(np.float32([KD[a][0][x.queryIdx].pt for x in m]),np.float32([KD[b][0][x.trainIdx].pt for x in m]),cv2.RANSAC,3); return H,int(q.sum())

def solve(off,pts,lines):
    k=1024/682.; A=[]
    S=np.array([[1/512.,0,-1],[0,1/512.,-.5],[0,0,1]]); U=np.array([[1/300.,0,-1],[0,1/300.,-.7],[0,0,1]])
    def im(u): return S@np.array([(u[0]-off[0])*k,(u[1]-off[1])*k,1.])
    for u,b in pts:
        p=im(u); q=U@np.array([*BP[b],1.]); A+=[np.r_[p*q[2],0*p,-q[0]*p]*3,np.r_[0*p,p*q[2],-q[1]*p]*3]
    for n,us in lines:
        w=W[n-1]; l=np.cross(U@np.array([w[0],w[1],1.]),U@np.array([w[2],w[3],1.])); l/=np.hypot(*l[:2])
        for u in us: A.append(np.kron(l,im(u)))
    M=np.linalg.svd(np.array(A))[2][-1].reshape(3,3); return np.linalg.inv(np.linalg.inv(U)@M@S)
seeds={seed:H0,
165:solve((1364,768),[((1761,780),0),((1887,887),1),((2030,1009),2),((1879,1119),4)],[(1,[(1652,768),(1857,1150)]),(2,[(1713,768),(2046,1126)]),(3,[(1793,768),(2046,940)])]),
226:solve((682,1152),[((709,1342),0),((870,1444),1),((1131,1364),3)],[(4,[(682,1235),(1355,1382)]),(3,[(682,1290),(1215,1536)]),(2,[(682,1372),(868,1536)])])}
R={}
for sd,H in seeds.items():
    H,s=refine(H,G[sd]); print('seed',sd,'%.1f'%s); L={sd:(H,s)}
    for rg in (range(sd+1,min(sd+46,len(G))),range(sd-1,max(sd-46,-1),-1)):
        for i in rg:
            j=i-1 if i>sd else i+1; M=step(j,i)
            if M is None or M[1]<12: break
            h,s2=refine(M[0]@L[j][0],G[i])
            if s2<11: break
            L[i]=(h,s2)
    print('  frames',min(L),max(L))
    for i,v in L.items():
        if i not in R or v[1]>R[i][1]: R[i]=v
print(len(R),'frames'); pickle.dump(R,open(T+'reg.pkl','wb'))
