exec(open('step3.py').read().split('# %% real box')[0].replace("jobdir=WORK / f'synthetic_{TAG}')", "jobdir=WORK / f'synthetic_{TAG}', write_residual=True)"))
res = np.fromfile(WORK / f'synthetic_{TAG}' / 'residual.f32', np.float32).reshape(syn.shape)
model_true = syn - 50
b = np.argsort(tf)[-12:]
print(' r drz   mean data-sky   mean resid   (ratio)')
for lo, hi in ((0, 8), (8, 16), (16, 32), (32, 48), (48, 64), (64, 96), (96, 128), (128, 160)):
    dv, rv = [], []
    for i in b:
        r = np.hypot(xx - tx[i], yy - ty[i]); m = (r >= lo) & (r < hi)
        dv.append(model_true[m]); rv.append(res[m])
    dv, rv = np.concatenate(dv), np.concatenate(rv)
    print(f'{lo:4d}-{hi:4d}  {dv.mean():10.3f}  {rv.mean():10.3f}  {rv.mean() / dv.mean():+.3f}')
