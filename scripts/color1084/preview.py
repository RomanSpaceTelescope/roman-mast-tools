"""Preview of the cropped PNG: whole image binned 32x on a grey background (shows the transparent area) + a 1200 px bin-1 inset."""
import sys
from PIL import Image
Image.MAX_IMAGE_PIXELS = None
im = Image.open(sys.argv[1]); W, H = im.size
small = im.reduce(32); bg = Image.new('RGBA', small.size, (90, 90, 90, 255)); bg.alpha_composite(small); bg.convert('RGB').save(sys.argv[2])
im.crop((W//2 - 600, H//2 - 400, W//2 + 600, H//2 + 400)).save(sys.argv[3])
