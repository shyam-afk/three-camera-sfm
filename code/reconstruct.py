"""Deterministic synthetic teaching experiment; NOT a run of COLMAP or SIFT.
Run from any directory: python code/reconstruct.py. Requires numpy, scipy, opencv-python, matplotlib.
Ground truth is used only to synthesize observations and label evaluation, not to fit poses.
"""
from pathlib import Path
import json, csv, shutil
import numpy as np
import cv2
from scipy.optimize import least_squares
from scipy.sparse import lil_matrix
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
ROOT=Path(__file__).resolve().parents[1]
K=np.array([[520.,0,320],[0,520,240],[0,0,1.]])
K3=np.array([[560.,0,320],[0,550,240],[0,0,1.]])
Ks=[K,K.copy(),K3]
def yaw(a):
    a=np.deg2rad(a); c,s=np.cos(a),np.sin(a)
    return np.array([[c,0,-s],[0,1,0],[s,0,c]])
def skew(t):
    x,y,z=t; return np.array([[0,-z,y],[z,0,-x],[-y,x,0]])
def project(X,R,t,K):
    Q=X@R.T+t; p=Q@K.T; return p[:,:2]/p[:,2:3]
def normalize(p):
    m=p.mean(0); d=np.linalg.norm(p-m,axis=1).mean(); s=np.sqrt(2)/d
    T=np.array([[s,0,-s*m[0]],[0,s,-s*m[1]],[0,0,1]])
    return (np.c_[p,np.ones(len(p))]@T.T)[:,:2],T
def eight(a,b):
    a,T=normalize(a); b,S=normalize(b); u,v=a.T; w,z=b.T
    A=np.c_[w*u,w*v,w,z*u,z*v,z,u,v,np.ones(len(u))]
    if np.linalg.matrix_rank(A)<8: raise ValueError('degenerate sample')
    _,_,V=np.linalg.svd(A,full_matrices=True); F=V[-1].reshape(3,3)
    U,s,V=np.linalg.svd(F); s[-1]=0; F=S.T@(U@np.diag(s)@V)@T
    return F/np.linalg.norm(F)
def sampson(F,a,b):
    a=np.c_[a,np.ones(len(a))]; b=np.c_[b,np.ones(len(b))]
    l=a@F.T; m=b@F; r=np.sum(b*l,axis=1)
    return np.abs(r)/np.sqrt(np.maximum(np.sum(l[:,:2]**2+m[:,:2]**2,axis=1),1e-20))
def ransac(a,b,seed=12,trials=300,threshold=1.):
    rng=np.random.default_rng(seed); records=[]; best=None
    for i in range(trials):
        ix=rng.choice(len(a),8,replace=False)
        try: F=eight(a[ix],b[ix])
        except ValueError: continue
        e=sampson(F,a,b); mask=e<threshold; score=(int(mask.sum()),-float(np.sum(np.minimum(e**2,threshold**2))))
        records.append(dict(sample=ix.tolist(),F=F.tolist(),errors=e.tolist(),count=score[0]))
        if best is None or score>best[0]: best=(score,F,mask)
    _,F,mask=best
    for _ in range(4):
        F=eight(a[mask],b[mask]); new=sampson(F,a,b)<threshold
        if np.array_equal(new,mask): break
        mask=new
    return F,mask,records

def triangulate(obs,poses,ks):
    A=[]
    for p,(R,t),k in zip(obs,poses,ks):
        M=k@np.c_[R,t]; u,v=p; A.extend([u*M[2]-M[0],v*M[2]-M[1]])
    _,_,V=np.linalg.svd(A); h=V[-1]; return h[:3]/h[3]
def decompose(E,a,b):
    U,s,V=np.linalg.svd(E)
    # Zero singular direction can be flipped without altering E.
    if np.linalg.det(U)<0: U[:,-1]*=-1
    if np.linalg.det(V)<0: V[-1,:]*=-1
    W=np.array([[0,-1,0],[1,0,0],[0,0,1.]])
    Ec=U@np.diag([(s[0]+s[1])/2]*2+[0])@V
    candidates=[]
    for R in [U@W@V,U@W.T@V]:
        for t in [U[:,2],-U[:,2]]:
            pts=np.array([triangulate([p,q],[(np.eye(3),np.zeros(3)),(R,t)],[K,K]) for p,q in zip(a,b)])
            good=(pts[:,2]>0)&((pts@R.T+t)[:,2]>0)
            candidates.append(dict(R=R.tolist(),t=t.tolist(),C=(-R.T@t).tolist(),positive=int(good.sum()),points=pts.tolist()))
    idx=int(np.argmax([c['positive'] for c in candidates])); return U,s,V,Ec,candidates,idx

def scene():
    rng=np.random.default_rng(21)
    # Landmarks sampled on visible stylized surfaces, not actual SIFT detections.
    pts=[]; groups=[]
    for i in range(110):
        g=i%5
        if g==0: p=[rng.uniform(-3.4,.4),rng.uniform(-1.5,2.3),11.8] # house front
        elif g==1: p=[.4,rng.uniform(-1.4,2.3),rng.uniform(11.9,15)] # house side
        elif g==2: p=[rng.uniform(1.1,2.8),rng.uniform(-1.8,.2),rng.uniform(12.8,14.1)] # tree canopy
        elif g==3: p=[rng.uniform(1.0,3.8),rng.uniform(1.3,2.2),rng.uniform(8.5,9.7)] # car
        else: p=[rng.uniform(-3.8,3.7),2.5,rng.uniform(8.7,15.5)] # ground
        pts.append(p);groups.append(['house front','house side','tree','car','ground'][g])
    return np.array(pts),groups

def draw_views(X,uv,ids,Rs,ts,groups):
    # Flat-shaded perspective illustration. Visibility IDs assigned for teaching.
    faces=[]
    def face(p,c): faces.append((np.array(p,float),c))
    def cuboid(x0,x1,y0,y1,z0,z1,colors):
        a,b,c,d,e,f,g,h=[(x,y,z) for z in [z0,z1] for y in [y0,y1] for x in [x0,x1]]
        for p,col in zip([[a,b,d,c],[e,f,h,g],[a,b,f,e],[c,d,h,g],[a,c,g,e],[b,d,h,f]],colors):face(p,col)
    face([(-9,2.5,5),(9,2.5,5),(9,2.5,24),(-9,2.5,24)],'#bac9ae')
    cuboid(-3.5,.4,-1.6,2.5,11.8,15.1,['#e9c394','#d2a578','#eacb9b','#af8c67','#cfaa82','#d5af86'])
    face([(-3.8,-1.6,11.65),(.7,-1.6,11.65),(-1.55,-3,11.65)],'#a85640')
    face([(-1.55,-3,11.65),(.7,-1.6,11.65),(.7,-1.6,15.3),(-1.55,-3,15.3)],'#9e4d39')
    face([(-3.8,-1.6,11.65),(-1.55,-3,11.65),(-1.55,-3,15.3),(-3.8,-1.6,15.3)],'#bc684d')
    for x in [-3.0,-.9]:
        face([(x,-.8,11.78),(x+.9,-.8,11.78),(x+.9,.25,11.78),(x,.25,11.78)],'#537e99')
        face([(x+.42,-.8,11.77),(x+.48,-.8,11.77),(x+.48,.25,11.77),(x+.42,.25,11.77)],'#f4e7d0')
    face([(-1.85,.55,11.77),(-.95,.55,11.77),(-.95,2.5,11.77),(-1.85,2.5,11.77)],'#785844')
    cuboid(1.85,2.12,.05,2.5,13.2,13.5,['#805d45']*6)
    # canopy made of 3D triangular facets
    center=np.array([2.,-.85,13.5]); radii=np.array([1.05,1.3,.8]);
    for i in range(8):
        a=2*np.pi*i/8; b=2*np.pi*(i+1)/8; p=center+radii*np.array([np.cos(a),0,np.sin(a)]); q=center+radii*np.array([np.cos(b),0,np.sin(b)])
        face([center+[0,-1.3,0],p,q],['#54875b','#6c9d68'][i%2]);face([center+[0,1.3,0],p,q],['#3e7550','#60905e'][i%2])
    cuboid(1,3.8,1.65,2.25,8.5,9.7,['#d45d48','#b7473a','#ed775e','#994839','#b84b3e','#bd4e3d'])
    cuboid(1.7,3.1,1.05,1.65,8.75,9.5,['#7594a6','#68889c','#e16c55','#b84b3e','#7693a1','#698a9b'])
    fig,axs=plt.subplots(1,3,figsize=(13.8,3.8),layout='constrained')
    for j,ax in enumerate(axs):
        ax.set(xlim=(0,640),ylim=(480,0),aspect='equal',facecolor='#dbeaf1'); ax.set_xticks([]);ax.set_yticks([])
        ax.set_title(f'CAMERA {j+1}  •  90 synthetic keypoints',fontsize=11,weight='bold')
        for P,col in sorted(faces,key=lambda item:np.mean((item[0]@Rs[j].T+ts[j])[:,2]),reverse=True):
            if np.min((P@Rs[j].T+ts[j])[:,2])>0:ax.add_patch(Polygon(project(P,Rs[j],ts[j],Ks[j]),closed=True,facecolor=col,edgecolor='#52636b',lw=.45))
        p=uv[j][ids[j]];ax.scatter(*p.T,s=13,c='#ffdf58',edgecolors='#172d3e',linewidths=.6,zorder=10)
        for idx in [0,1,14,32,45,60,76,90]:
            if idx in ids[j]:
                k=ids[j].index(idx)+1;u,v=uv[j][idx];ax.annotate(str(k),(u,v),xytext=(4,-4),textcoords='offset points',fontsize=7,color='#122638',bbox=dict(fc='white',ec='none',alpha=.85,pad=.6),zorder=11)
        fig2,ax2=plt.subplots(figsize=(6.4,4.8),dpi=100);fig2.patch.set_facecolor('#dbeaf1'); ax2.set_position([0,0,1,1]);ax2.set(xlim=(0,640),ylim=(480,0),aspect='equal',facecolor='#dbeaf1');ax2.axis('off')
        for P,col in sorted(faces,key=lambda item:np.mean((item[0]@Rs[j].T+ts[j])[:,2]),reverse=True):
            if np.min((P@Rs[j].T+ts[j])[:,2])>0: ax2.add_patch(Polygon(project(P,Rs[j],ts[j],Ks[j]),closed=True,facecolor=col,edgecolor='#52636b',lw=.7))
        # Small stable texture markers on projected landmarks for optional real SIFT demonstration.
        for i in ids[j]:
            u,v=uv[j][i]; ax2.plot(u,v,marker=['+','x','o','s','^'][i%5],markersize=3.0,color='#304a50',alpha=.75,lw=.5)
        fig2.savefig(ROOT/'assets'/f'camera{j+1}.png',dpi=100);plt.close(fig2)
    fig.savefig(ROOT/'assets'/'three_views.png',dpi=170);plt.close(fig)

def main():
    X,groups=scene(); Rs=[np.eye(3),yaw(-7),yaw(7)]; Cs=[np.zeros(3),np.array([1.7,.15,.25]),np.array([-1.4,-.1,.3])];ts=[-r@c for r,c in zip(Rs,Cs)]
    rng=np.random.default_rng(7); uv=[project(X,r,t,k)+rng.normal(0,.12,(len(X),2)) for r,t,k in zip(Rs,ts,Ks)]
    ids=[list(range(90)),list(range(76))+list(range(90,104)),list(range(60))+list(range(76,88))+list(range(90,102))+list(range(104,110))]
    # Reorder local IDs independently; names are image-local, physical IDs only evaluation.
    for j in [1,2]: rng.shuffle(ids[j])
    a_ids=list(range(76)); b_ids=list(range(76))
    avail=list(range(90,104)); pool=list(range(76,90))
    Ftrue=np.linalg.inv(K).T@skew(ts[1])@Rs[1]@np.linalg.inv(K)
    for _ in range(4):
        i,q=max(((i,q) for i in pool for q in avail),key=lambda v:sampson(Ftrue,uv[0][[v[0]]],uv[1][[v[1]]])[0]); a_ids.append(i);b_ids.append(q);avail.remove(q);pool.remove(i)
    a=uv[0][a_ids];b=uv[1][b_ids]; F,mask,trials=ransac(a,b)
    E=K.T@F@K;U,s,V,Ec,candidates,idx=decompose(E,a[mask],b[mask]); chosen=candidates[idx];R2=np.array(chosen['R']);t2=np.array(chosen['t']);P0=np.array(chosen['points']); initids=np.array(a_ids)[mask]
    assert np.array_equal(np.array(a_ids)[mask],np.array(b_ids)[mask]), 'unexpected false inlier in synthetic demo'
    # Associate image 3 using synthetic correct feature-track IDs (not oracle poses).
    shared=[int(i) for i in initids if i in ids[2]]; ix=[list(initids).index(i) for i in shared]
    cv2.setRNGSeed(42);ok,rv,tv,inl=cv2.solvePnPRansac(np.ascontiguousarray(P0[ix]),np.ascontiguousarray(uv[2][shared]),K3,None,iterationsCount=1000,reprojectionError=2.,confidence=.999,flags=cv2.SOLVEPNP_EPNP)
    assert ok; rv,tv=cv2.solvePnPRefineLM(P0[ix][inl.ravel()],uv[2][shared][inl.ravel()],K3,None,rv,tv); R3=cv2.Rodrigues(rv)[0];t3=tv.ravel()
    poses=[(np.eye(3),np.zeros(3)),(R2,t2),(R3,t3)]; recids=initids.tolist(); P=list(P0); new=[]
    for i in ids[2]:
        if i in recids: continue
        views=[j for j in range(3) if i in ids[j]]
        if len(views)<2: continue
        p=triangulate([uv[j][i] for j in views],[poses[j] for j in views],[Ks[j] for j in views]);recids.append(i);P.append(p);new.append(i)
    P=np.array(P); obs=[(j,k,uv[j][i]) for k,i in enumerate(recids) for j in range(3) if i in ids[j]]
    # Fix camera 1 and baseline length; use two tangent components for t2 (unit sphere).
    b1=np.cross(t2,[0,1,0]);b1/=np.linalg.norm(b1);b2=np.cross(t2,b1)
    def unpack(v):
        r2=cv2.Rodrigues(v[:3])[0];t=t2+b1*v[3]+b2*v[4];t/=np.linalg.norm(t)
        return [(np.eye(3),np.zeros(3)),(r2,t),(cv2.Rodrigues(v[5:8])[0],v[8:11])],v[11:].reshape(-1,3)
    def residual(v):
        ps,p=unpack(v);out=[]
        for j,k,q in obs:out.extend(project(p[k:k+1],*ps[j],Ks[j])[0]-q)
        return np.array(out)
    v0=np.r_[cv2.Rodrigues(R2)[0].ravel(),0,0,rv.ravel(),t3,P.ravel()]
    spars=lil_matrix((2*len(obs),len(v0)),dtype=int)
    for n,(j,k,q) in enumerate(obs):
        if j==1:spars[2*n:2*n+2,:5]=1
        if j==2:spars[2*n:2*n+2,5:11]=1
        spars[2*n:2*n+2,11+3*k:14+3*k]=1
    opt=least_squares(residual,v0,jac_sparsity=spars.tocsr(),max_nfev=300,ftol=1e-6,xtol=1e-6,gtol=1e-6)
    finalposes,finalP=unpack(opt.x); rms=lambda v:float(np.sqrt(np.mean(np.sum(residual(v).reshape(-1,2)**2,axis=1))))
    # Record actual computed numbers and selected trial data, including poor and best candidates.
    selected=trials[:8]; best=max(trials,key=lambda x:x['count']);
    if best not in selected:selected.append(best)
    def serialposes(p):return [dict(R=r.tolist(),t=t.tolist(),C=(-r.T@t).tolist()) for r,t in p]
    data=dict(K=[k.tolist() for k in Ks],truth=serialposes(list(zip(Rs,ts))),uv=[p.tolist() for p in uv],ids=ids,groups=groups,world=X.tolist(),pairs=[dict(a=i,b=j,k1=ids[0].index(i)+1,k2=ids[1].index(j)+1) for i,j in zip(a_ids,b_ids)],F=F.tolist(),errors=sampson(F,a,b).tolist(),mask=mask.tolist(),trials=selected,total_trials=len(trials),E=E.tolist(),E_projected=Ec.tolist(),U=U.tolist(),singular=s.tolist(),Vt=V.tolist(),candidates=candidates,chosen=idx,initial_ids=initids.tolist(),initial_points=P0.tolist(),pnp_shared=shared,pnp_inliers=len(inl),new_ids=new,rec_ids=recids,pre_points=P.tolist(),final_points=finalP.tolist(),pre_poses=serialposes(poses),final_poses=serialposes(finalposes),rms_before=rms(v0),rms_after=rms(opt.x),ba_success=bool(opt.success),ba_message=opt.message,baseline=float(np.linalg.norm(Cs[1])))
    (ROOT/'data'/'experiment.json').write_text(json.dumps(data,indent=2));(ROOT/'docs'/'experiment.js').write_text('window.EXPERIMENT = '+json.dumps(data,separators=(',',':'))+';\n')
    with (ROOT/'data'/'matches.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['pair','keypoint1','keypoint2','u1','v1','u2','v2','sampson_px','inlier','true_match'])
        for n,p in enumerate(data['pairs']):w.writerow([n+1,p['k1'],p['k2'],*a[n],*b[n],data['errors'][n],int(mask[n]),int(p['a']==p['b'])])
    with (ROOT/'data'/'reconstruction.ply').open('w') as f:
        f.write(f'ply\nformat ascii 1.0\nelement vertex {len(finalP)}\nproperty float x\nproperty float y\nproperty float z\nend_header\n');np.savetxt(f,finalP,fmt='%.8f')
    draw_views(X,uv,ids,Rs,ts,groups)
    # 3D result top/oblique view
    fig=plt.figure(figsize=(8.8,5.0),layout='constrained');ax=fig.add_subplot(projection='3d');
    old=len(initids); ax.scatter(*finalP[:old].T,s=18,c='#237c88',label='Initial points');ax.scatter(*finalP[old:].T,s=24,c='#db8b36',label='New from Camera 3')
    for j,p in enumerate(finalposes):
        r,t=p;c=-r.T@t;ax.scatter(*c,s=65,c='#a84d45',marker='^');ax.text(*c,f' C{j+1}');d=r.T@np.array([0,0,1.]);ax.quiver(*c,*d,length=1,color='#a84d45')
    ax.set(xlabel='X',ylabel='Y (down)',zlabel='Z (forward)',title='Three-camera reconstruction • arbitrary scale');ax.invert_yaxis();ax.view_init(elev=18,azim=-75);ax.legend(loc='upper left');fig.savefig(ROOT/'assets'/'reconstruction.png',dpi=160);plt.close(fig)
    (ROOT/'docs'/'assets').mkdir(exist_ok=True)
    for name in ['camera1.png','camera2.png','camera3.png','three_views.png','reconstruction.png']: shutil.copy2(ROOT/'assets'/name, ROOT/'docs'/'assets'/name)
    print({k:data[k] for k in ['chosen','pnp_inliers','rms_before','rms_after','ba_success','ba_message']});print('inliers',sum(mask),'new',len(new),'total',len(P),'trial counts',[x['count'] for x in selected]);print('positive',[c['positive'] for c in candidates]);print('F',F,'E',E)
if __name__=='__main__':main()
