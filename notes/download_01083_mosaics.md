# Download commands: 01083 mosaics (tar.gz)

Source folder on the host:
`/home/mrizzo/roman_it_shared/roman-mast-tools/s3-east2/mrizzo/01083/mosaics`

Replace `USER@HOST` with the machine you are pulling from.

## Files

- `_n24_f062-f158-f213_rgb_mosaic_zoom.tar.gz` (about 106 MB)
- `filter_F062_n24/filter_F062_n24_hips.tar.gz`
- `filter_F106_n24/filter_F106_n24_hips.tar.gz`
- `filter_F146_n24/filter_F146_n24_hips.tar.gz`
- `filter_F158_n24/filter_F158_n24_hips.tar.gz`
- `filter_F213_n24/filter_F213_n24_hips.tar.gz`

## Option 1: rsync, keeping the folder layout

```bash
SRC=/home/mrizzo/roman_it_shared/roman-mast-tools/s3-east2/mrizzo/01083/mosaics
mkdir -p 01083-mosaics && cd 01083-mosaics
rsync -avP --include='*/' --include='*.tar.gz' --exclude='*' USER@HOST:$SRC/ .
```

## Option 2: scp, one file at a time

```bash
HOST=USER@HOST
BASE=/home/mrizzo/roman_it_shared/roman-mast-tools/s3-east2/mrizzo/01083/mosaics
mkdir -p 01083-mosaics/filter_F062_n24 01083-mosaics/filter_F106_n24 01083-mosaics/filter_F146_n24 01083-mosaics/filter_F158_n24 01083-mosaics/filter_F213_n24
scp $HOST:$BASE/_n24_f062-f158-f213_rgb_mosaic_zoom.tar.gz 01083-mosaics/
scp $HOST:$BASE/filter_F062_n24/filter_F062_n24_hips.tar.gz 01083-mosaics/filter_F062_n24/
scp $HOST:$BASE/filter_F106_n24/filter_F106_n24_hips.tar.gz 01083-mosaics/filter_F106_n24/
scp $HOST:$BASE/filter_F146_n24/filter_F146_n24_hips.tar.gz 01083-mosaics/filter_F146_n24/
scp $HOST:$BASE/filter_F158_n24/filter_F158_n24_hips.tar.gz 01083-mosaics/filter_F158_n24/
scp $HOST:$BASE/filter_F213_n24/filter_F213_n24_hips.tar.gz 01083-mosaics/filter_F213_n24/
```

## Option 3: copy locally on the same machine

```bash
SRC=/home/mrizzo/roman_it_shared/roman-mast-tools/s3-east2/mrizzo/01083/mosaics
mkdir -p ~/downloads/01083-mosaics
cd "$SRC" && cp --parents $(find . -name '*.tar.gz') ~/downloads/01083-mosaics/
```
