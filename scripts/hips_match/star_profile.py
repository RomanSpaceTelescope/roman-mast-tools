import sys, numpy as np; sys.path.insert(0,'scripts/hips_match'); import common as C
r,d,w=C.tan_grid(50.242000,-37.450111,2/60,1200)
rd={'pro':lambda o,n:C.read_pro(o,n)}; rd.update({f:(lambda o,n,f=f:C.read_ours(f,o,n)) for f in C.OURS})
S=C.sample(r,d,12,rd); yy,xx=np.mgrid[0:1200,0:1200]; rr=np.hypot(xx-600,yy-600)*0.1
print('r"  pro(R,G,B)  ', ' '.join(C.OURS))
for a in [0,0.3,0.6,1,1.5,2,3,4,6,8,12,20,30,45,60]:
    m=(rr>=a)&(rr<max(a*1.2,a+0.3)); p=np.nanmedian(S['pro'][m][:,:3],0)
    print(f'{a:5.1f} {p.round(0)} ', ' '.join(f'{np.nanmedian(S[f][m]):9.3f}({np.isnan(S[f][m]).mean():.0%})' for f in C.OURS))
