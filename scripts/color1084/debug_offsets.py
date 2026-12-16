import json,numpy as np
from PIL import Image
Image.MAX_IMAGE_PIXELS=None
im=Image.open('/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/mosaics_full_satjump_20261212/color_png/color5_view_bin1_full.png')
W,H=im.size; x0=34803.193-W/2; y0=34529.921-H/2
S=json.load(open('scripts/color1084/stars_plane.json'))
for sx,sy in S:
    c=int(round(sx-x0-.5)); r=int(round(H-(sy-y0-.5))); R=400
    cut=np.asarray(im.crop((c-R,r-R,c+R+1,r+R+1)).convert('L'),float)
    from scipy.ndimage import uniform_filter
    f=uniform_filter(cut,7); k=np.unravel_index(np.argmax(f),f.shape)
    print('%8.0f %8.0f  d=(%4d,%4d) peak %.0f'%(sx,sy,k[1]-R,k[0]-R,f.max()))
