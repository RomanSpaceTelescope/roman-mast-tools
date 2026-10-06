#!/usr/bin/env python
"""Where this machine's S3 traffic goes, and what each byte costs.

The tools move two kinds of S3 traffic:

* **MAST inputs.** Every SCA that roman-phot, roman-fits, roman-mosaic,
  roman-color, ... streams comes from a MAST pre-signed URL pointing at an
  STScI bucket (``roman-hlpp-arch-stor-l2-ops``, us-east-1, as of 2026-10).
  Streaming reads data + dq + err: ~132 MB of a 210 MB cal file per SCA,
  ~2.4 GB per 18-SCA exposure (measured 2026-10-06).
* **Outputs.** Whatever is written to an S3 bucket, usually through a
  Mountpoint-S3 mount (``/mnt/roman-science-*``): tens to a few hundred MB
  per roman-phot exposure, GB for stacks and mosaics. Tools that read those
  outputs back (roman-catalog, roman-trend, roman-phot --stack-dir, ...)
  download them again.

What a byte costs depends on the network path, not on the client: Mountpoint,
boto3, s3fs and the AWS CLI all send the same HTTPS requests to the same S3
endpoint, and the VPC route table decides whether they go through a NAT
gateway (paid per GB), an internet gateway or an S3 gateway endpoint (free in
the same region). Gateway endpoints only cover buckets in the instance's own
region; traffic to a bucket in another region also pays inter-region transfer.

This tool finds out, from inside the machine:

* where it runs (EC2 instance metadata: region, VPC, subnet, public IP);
* for each PATH: the Mountpoint-S3 mount and bucket behind it (or an
  ``s3://`` URI given directly), and that bucket's region;
* the subnet's route table and S3 VPC endpoints (needs ec2:Describe*
  permission; reported as unknown otherwise);
* the path and the price per GB for the MAST inputs and for each bucket, with
  an estimate per exposure and per ``--exposures`` exposures, and the fix.

Prices are us-east list prices (2026), for orientation only.

Usage
-----
    roman-s3-check /mnt/roman-science-east-2/mrizzo/outputs
    roman-s3-check s3://smdc-rom-com-ops/rrn-ops --exposures 5000
    roman-s3-check /mnt/roman-science-east-2/mrizzo/outputs --sizes
    roman-s3-check --mast-file r0104303001001001001_0001_wfi01_f062_cal.asdf
"""

import argparse
import os
import re
import sys
import urllib.error
import urllib.request

# USD per GB, us-east list prices (2026).
NAT_PER_GB = 0.045            # NAT gateway data processing, both directions
INTER_REGION_PER_GB = 0.02    # data transfer between regions (EC2 side)
INTER_REGION_PAIR_PER_GB = {frozenset(('us-east-1', 'us-east-2')): 0.01}
INTERNET_OUT_PER_GB = 0.09    # S3 → internet, billed to the bucket owner

# MAST serves Roman L2 files from this bucket (measured 2026-10-06 from the
# pre-signed URL MAST redirects to). --mast-file re-measures it.
MAST_DATA_BUCKET = 'roman-hlpp-arch-stor-l2-ops'
MAST_DATA_REGION = 'us-east-1'
# GB pulled from MAST per SCA by roman_fits._stream_one_sca (data + dq + err).
MAST_GB_PER_SCA = 0.132
N_SCA = 18

IMDS_DEFAULT = 'http://169.254.169.254'


def _log(msg):
    print(f'[roman-s3-check] {msg}', file=sys.stderr)


# ---------------------------------------------------------------------------
# Where am I? (EC2 instance metadata, IMDSv2)
# ---------------------------------------------------------------------------

def instance_info(timeout=1.0):
    """EC2 instance metadata, or None when not on EC2.

    Returns dict(region, az, instance_type, vpc_id, subnet_id, public_ipv4).
    `AWS_EC2_METADATA_SERVICE_ENDPOINT` overrides the address (as in botocore).
    """
    base = os.environ.get('AWS_EC2_METADATA_SERVICE_ENDPOINT', IMDS_DEFAULT).rstrip('/')
    try:
        req = urllib.request.Request(
            f'{base}/latest/api/token', method='PUT',
            headers={'X-aws-ec2-metadata-token-ttl-seconds': '60'})
        with urllib.request.urlopen(req, timeout=timeout) as r:
            token = r.read().decode()
    except (OSError, urllib.error.URLError):
        return None

    def get(path):
        req = urllib.request.Request(f'{base}/latest/meta-data/{path}',
                                     headers={'X-aws-ec2-metadata-token': token})
        try:
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read().decode().strip()
        except (OSError, urllib.error.URLError):
            return None

    az = get('placement/availability-zone')
    info = {'region': get('placement/region') or (az[:-1] if az else None),
            'az': az, 'instance_type': get('instance-type'),
            'public_ipv4': get('public-ipv4'), 'vpc_id': None, 'subnet_id': None}
    mac = get('mac')
    if mac:
        info['vpc_id'] = get(f'network/interfaces/macs/{mac}/vpc-id')
        info['subnet_id'] = get(f'network/interfaces/macs/{mac}/subnet-id')
    return info


# ---------------------------------------------------------------------------
# Which bucket is behind a path? (Mountpoint-S3 mounts)
# ---------------------------------------------------------------------------

def parse_mountinfo(text):
    """[(mount_dir, fstype, source)] from /proc/self/mountinfo text."""
    mounts = []
    for line in text.splitlines():
        left, sep, right = line.partition(' - ')
        if not sep:
            continue
        fields, rfields = left.split(), right.split()
        if len(fields) < 5 or len(rfields) < 2:
            continue
        mount_dir = fields[4].replace('\\040', ' ')
        mounts.append((mount_dir, rfields[0], rfields[1]))
    return mounts


def find_mount(path, mounts):
    """The (mount_dir, fstype, source) that holds `path` (longest prefix)."""
    path = os.path.realpath(path) if not path.startswith('s3://') else path
    best = None
    for m in mounts:
        d = m[0].rstrip('/') or '/'
        if path == d or path.startswith(d if d == '/' else d + '/'):
            if best is None or len(d) > len(best[0].rstrip('/') or '/'):
                best = m
    return best


# mount-s3 options that take a value (the rest are flags).
_MOUNTPOINT_VALUE_OPTS = {
    '--region', '--endpoint-url', '--prefix', '--cache', '--cache-xz',
    '--max-cache-size', '--metadata-ttl', '--part-size', '--read-part-size',
    '--write-part-size', '--max-threads', '--profile', '--storage-class',
    '--sse', '--sse-kms-key-id', '--uid', '--gid', '--dir-mode', '--file-mode',
    '--log-directory', '--bind', '--maximum-throughput-gbps',
    '--user-agent-prefix', '--expected-bucket-owner', '--upload-checksums',
    '--negative-metadata-ttl', '-l',
}


def parse_mount_s3_args(argv):
    """dict(bucket, directory, options) from a mount-s3 command line."""
    positional, opts = [], {}
    i = 1
    while i < len(argv):
        tok = argv[i]
        if tok.startswith('-'):
            name, eq, val = tok.partition('=')
            if eq:
                opts[name] = val
            elif name in _MOUNTPOINT_VALUE_OPTS and i + 1 < len(argv):
                opts[name] = argv[i + 1]
                i += 1
            else:
                opts[name] = True
        else:
            positional.append(tok)
        i += 1
    if len(positional) < 2:
        return None
    return {'bucket': positional[0], 'directory': positional[1], 'options': opts}


def mount_s3_processes(proc='/proc'):
    """Parsed command lines of every running mount-s3 process we can read."""
    found = []
    try:
        pids = [p for p in os.listdir(proc) if p.isdigit()]
    except OSError:
        return found
    for pid in pids:
        try:
            with open(os.path.join(proc, pid, 'cmdline'), 'rb') as f:
                argv = [a.decode(errors='replace') for a in f.read().split(b'\0') if a]
        except OSError:
            continue
        if argv and os.path.basename(argv[0]) == 'mount-s3':
            parsed = parse_mount_s3_args(argv)
            if parsed:
                found.append(parsed)
    return found


def _file_cache_id(mount_dir):
    """AWS File Cache fs-id from the `.s3files-lost+found-fs-*` marker, or None."""
    try:
        for name in os.listdir(mount_dir):
            m = re.match(r'\.s3files-lost\+found-(fs-[0-9a-f]+)$', name)
            if m:
                return m.group(1)
    except OSError:
        pass
    return None


def bucket_for_path(path, mounts, processes):
    """(bucket, key_prefix, mount dict or None) for a local path or s3:// URI."""
    if path.startswith('s3://'):
        bucket, _, key = path[5:].partition('/')
        return bucket, key, None
    m = find_mount(path, mounts)
    if m is None:
        return None, None, None
    if m[1].startswith('fuse') and 'mountpoint-s3' in m[2]:
        mount = {'dir': m[0], 'fstype': m[1], 'source': m[2], 'options': {}}
        for p in processes:
            if os.path.realpath(p['directory']).rstrip('/') == m[0].rstrip('/'):
                mount['options'] = p['options']
                rel = os.path.relpath(os.path.realpath(path), m[0])
                prefix = p['options'].get('--prefix') or ''
                key = '' if rel == '.' else rel
                return p['bucket'], prefix + key, mount
        return None, None, mount
    if m[1].startswith('nfs') and m[2].startswith('127.0.0.1:'):
        fs_id = _file_cache_id(m[0])
        if fs_id:
            mount = {'dir': m[0], 'fstype': m[1], 'source': m[2],
                     'options': {}, 'file_cache_id': fs_id}
            return None, None, mount
    return None, None, None


def bucket_region(bucket, timeout=10):
    """A bucket's region from S3's x-amz-bucket-region header (no credentials)."""
    import requests
    url = (f'https://s3.amazonaws.com/{bucket}' if '.' in bucket
           else f'https://{bucket}.s3.amazonaws.com')
    try:
        r = requests.head(url, timeout=timeout, allow_redirects=False)
    except requests.RequestException as e:
        _log(f'region lookup for {bucket} failed: {e}')
        return None
    return r.headers.get('x-amz-bucket-region')


def mast_data_bucket(filename):
    """(bucket, region) behind MAST's pre-signed URL for `filename` (needs a token)."""
    from urllib.parse import urlparse
    import roman_mast
    missions = roman_mast.connect()
    url = missions._get_download_url(filename)
    session = getattr(missions, '_session', None)
    import requests
    r = (session or requests).get(url, allow_redirects=False, stream=True, timeout=60)
    r.close()
    loc = r.headers.get('Location')
    if not loc:
        raise RuntimeError(f'MAST answered {r.status_code} without a redirect')
    host = urlparse(loc).netloc.split(':')[0]
    m = re.match(r'(?:(?P<b>.+)\.)?s3[.-](?P<r>[a-z0-9-]+)\.amazonaws\.com$', host)
    if m and m.group('b'):
        return m.group('b'), m.group('r')
    bucket = urlparse(loc).path.lstrip('/').split('/')[0]
    return bucket, bucket_region(bucket)


# ---------------------------------------------------------------------------
# Route table + VPC endpoints (botocore, ec2:Describe*)
# ---------------------------------------------------------------------------

def network_facts(info):
    """dict(default_route, s3_endpoints, error) for the instance's subnet.

    default_route: 'nat' | 'igw' | 'other' | None (no 0.0.0.0/0 route).
    s3_endpoints: [dict(id, type, private_dns, applies)] for this region's S3
    service in the VPC; `applies` = a gateway endpoint on the subnet's route
    table (or an interface endpoint, which applies to the whole VPC).
    """
    out = {'default_route': None, 's3_endpoints': [], 'route_table': None, 'error': None}
    try:
        import botocore.session
        from botocore.exceptions import BotoCoreError, ClientError
    except ImportError:
        out['error'] = 'botocore is not installed (pip install boto3)'
        return out
    region, vpc, subnet = info['region'], info['vpc_id'], info['subnet_id']
    try:
        ec2 = botocore.session.get_session().create_client('ec2', region_name=region)
        tables = ec2.describe_route_tables(
            Filters=[{'Name': 'association.subnet-id', 'Values': [subnet]}])['RouteTables']
        if not tables:
            tables = ec2.describe_route_tables(
                Filters=[{'Name': 'vpc-id', 'Values': [vpc]},
                         {'Name': 'association.main', 'Values': ['true']}])['RouteTables']
        eps = ec2.describe_vpc_endpoints(
            Filters=[{'Name': 'vpc-id', 'Values': [vpc]},
                     {'Name': 'service-name', 'Values': [f'com.amazonaws.{region}.s3']}]
        )['VpcEndpoints']
    except (BotoCoreError, ClientError) as e:
        out['error'] = f'{type(e).__name__}: {e}'
        return out
    out.update(summarize_routes(tables[0] if tables else None, eps))
    return out


def summarize_routes(table, endpoints):
    """Pure part of network_facts: one route table + the VPC's S3 endpoints."""
    out = {'default_route': None, 's3_endpoints': [],
           'route_table': table.get('RouteTableId') if table else None}
    if table:
        for r in table.get('Routes', []):
            if r.get('DestinationCidrBlock') != '0.0.0.0/0':
                continue
            if r.get('NatGatewayId'):
                out['default_route'] = 'nat'
            elif str(r.get('GatewayId', '')).startswith('igw-'):
                out['default_route'] = 'igw'
            else:
                out['default_route'] = 'other'
    for ep in endpoints:
        if ep.get('State', 'available') not in ('available', 'Available'):
            continue
        kind = ep.get('VpcEndpointType', 'Gateway')
        applies = (kind == 'Interface'
                   or bool(table and table.get('RouteTableId') in ep.get('RouteTableIds', [])))
        out['s3_endpoints'].append({'id': ep.get('VpcEndpointId'), 'type': kind,
                                    'private_dns': bool(ep.get('PrivateDnsEnabled')),
                                    'applies': applies})
    return out


# ---------------------------------------------------------------------------
# Path + price per GB
# ---------------------------------------------------------------------------

def inter_region_per_gb(a, b):
    return INTER_REGION_PAIR_PER_GB.get(frozenset((a, b)), INTER_REGION_PER_GB)


def _cross_region_fix(region, bucket_reg, own_bucket):
    if own_bucket:
        return (f'keep compute and bucket in one region (bucket {bucket_reg}, compute '
                f'{region}) with an S3 gateway endpoint: gateway endpoints do not reach '
                f'other regions')
    return (f'run the compute in {bucket_reg}, where this bucket is, with an S3 gateway '
            f'endpoint: gateway endpoints do not reach other regions')


def classify(info, net, bucket_reg, *, own_bucket, upload, endpoint_url=None):
    """Path and cost for traffic between this machine and a bucket.

    Returns dict(path, per_gb, per_gb_max, payer_note, fix). `per_gb` is what
    this account pays per GB; `per_gb_max` differs when the route is unknown.
    own_bucket: the bucket is in our account (we pay its internet egress).
    upload: we write to it (else we read from it).
    """
    if info is None:
        if upload:
            return dict(path='internet (not on AWS)', per_gb=0.0, per_gb_max=0.0,
                        payer_note='uploads into S3 are free', fix=None)
        cost = INTERNET_OUT_PER_GB if own_bucket else 0.0
        return dict(path='internet (not on AWS)', per_gb=cost, per_gb_max=cost,
                    payer_note=('S3 egress to the internet, billed to you as bucket owner'
                                if own_bucket else 'egress billed to the bucket owner'),
                    fix=('run the reading jobs inside AWS, in the bucket\'s region'
                         if own_bucket else None))
    region = info['region']
    if bucket_reg is None:
        return dict(path='unknown (bucket region not found)', per_gb=None, per_gb_max=None,
                    payer_note='', fix=None)
    same = bucket_reg == region
    endpoints = net.get('s3_endpoints') or []
    gw = any(e['applies'] and e['type'] == 'Gateway' for e in endpoints)
    iface = [e for e in endpoints if e['applies'] and e['type'] == 'Interface']
    route = net.get('default_route')
    route_known = net.get('error') is None and net.get('route_table') is not None
    if not route_known:
        route = 'igw' if info.get('public_ipv4') else None

    inter = 0.0
    note = []
    if not same:
        # EC2 → other region is billed to us; other region → EC2 to the bucket owner.
        if upload or own_bucket:
            inter = inter_region_per_gb(region, bucket_reg)
            note.append(f'inter-region {region} ↔ {bucket_reg} ${inter:.3f}/GB')
        else:
            note.append('inter-region transfer billed to the bucket owner')

    if same and gw:
        return dict(path=f'S3 gateway endpoint ({region})', per_gb=0.0, per_gb_max=0.0,
                    payer_note='private and free', fix=None)
    if same and iface:
        uses_it = iface[0]['private_dns'] or bool(endpoint_url)
        if uses_it:
            return dict(path=f'S3 interface endpoint ({region})', per_gb=0.01, per_gb_max=0.01,
                        payer_note='PrivateLink data processing ~$0.01/GB',
                        fix='a gateway endpoint for S3 would be free')
        note.append('an S3 interface endpoint exists but private DNS is off and no '
                    'endpoint URL is set, so it is not used')

    if route == 'nat':
        per = NAT_PER_GB + inter
        note.insert(0, f'NAT gateway processing ${NAT_PER_GB:.3f}/GB')
        fix = (f'add an S3 gateway VPC endpoint to route table {net.get("route_table")} '
               f'(free; covers Mountpoint, boto3, s3fs, MAST URLs alike)' if same else
               _cross_region_fix(region, bucket_reg, own_bucket))
        return dict(path='NAT gateway' + ('' if same else ' + inter-region'),
                    per_gb=per, per_gb_max=per, payer_note='; '.join(note), fix=fix)
    if route == 'igw':
        return dict(path='internet gateway' + ('' if same else ' + inter-region'),
                    per_gb=inter, per_gb_max=inter,
                    payer_note='; '.join(note) or 'same-region S3 ↔ EC2 is free',
                    fix=(None if same else f'use a bucket in {region}, or run in {bucket_reg}'))
    if route is None and not route_known:
        # No public IP and no permission to read the route table: a gateway
        # endpoint (same region only) makes it free, a NAT gateway does not.
        if same:
            return dict(path='private subnet, route unknown (free with an S3 gateway '
                             'endpoint, NAT otherwise)',
                        per_gb=0.0, per_gb_max=NAT_PER_GB, payer_note='; '.join(note),
                        fix='ask the account admin whether the subnet\'s route table has '
                            'an S3 gateway endpoint; if not, add one (free)')
        return dict(path='private subnet, probably NAT gateway + inter-region',
                    per_gb=NAT_PER_GB + inter, per_gb_max=NAT_PER_GB + inter,
                    payer_note='; '.join([f'NAT gateway processing ${NAT_PER_GB:.3f}/GB'] + note),
                    fix=_cross_region_fix(region, bucket_reg, own_bucket))
    return dict(path=f'{route or "no default route"}' + ('' if same else ' + inter-region'),
                per_gb=inter, per_gb_max=inter, payer_note='; '.join(note), fix=None)


# ---------------------------------------------------------------------------
# Output sizes
# ---------------------------------------------------------------------------

def tree_sizes(root, depth=2):
    """(total_bytes, n_files, {subdir at `depth`: bytes}, {extension: bytes})."""
    total, nfiles, by_dir, by_ext = 0, 0, {}, {}
    root = os.path.abspath(root)
    for dirpath, _, files in os.walk(root):
        rel = os.path.relpath(dirpath, root)
        parts = [] if rel == '.' else rel.split(os.sep)
        key = os.sep.join(parts[:depth]) or '.'
        for fn in files:
            try:
                size = os.path.getsize(os.path.join(dirpath, fn))
            except OSError:
                continue
            total += size
            nfiles += 1
            by_dir[key] = by_dir.get(key, 0) + size
            ext = fn.rsplit('.', 1)[-1].lower() if '.' in fn else '(none)'
            by_ext[ext] = by_ext.get(ext, 0) + size
    return total, nfiles, by_dir, by_ext


def per_exposure_gb(root):
    """Mean GB per roman-phot exposure folder ({program}/exposures/{label}) under root."""
    import glob
    dirs = [d for d in glob.glob(os.path.join(root, '*', 'exposures', '*'))
            + glob.glob(os.path.join(root, 'exposures', '*')) if os.path.isdir(d)]
    if not dirs:
        return None
    return _gb(sum(tree_sizes(d)[0] for d in dirs)) / len(dirs)


def _print_sizes(path):
    """Print bytes by folder and file type under path; return GB per exposure."""
    total, n, by_dir, by_ext = tree_sizes(path)
    print(f'    {n} files, {_gb(total):.2f} GB')
    for d, b in sorted(by_dir.items(), key=lambda kv: -kv[1])[:8]:
        print(f'      {_gb(b):9.3f} GB  {d}')
    print('      by type: ' + ', '.join(
        f'{e} {_gb(b):.2f} GB' for e, b in sorted(by_ext.items(), key=lambda kv: -kv[1])[:6]))
    out_gb = per_exposure_gb(path)
    if out_gb is not None:
        print(f'    roman-phot: {out_gb * 1e3:.0f} MB per exposure folder')
    return out_gb


def _gb(nbytes):
    return nbytes / 1e9


def _money(per_gb, gb):
    return '—' if per_gb is None else f'${per_gb * gb:,.2f}'


def _rate(c):
    if c['per_gb'] is None:
        return '?'
    if c['per_gb_max'] not in (None, c['per_gb']):
        return f'${c["per_gb"]:.3f}–{c["per_gb_max"]:.3f}'
    return f'${c["per_gb"]:.3f}'


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def main(argv=None):
    ap = argparse.ArgumentParser(
        prog='roman-s3-check',
        description='Report the network path and the cost per GB of S3 traffic from '
                    'this machine: MAST inputs and the output buckets behind PATHs.',
        formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    ap.add_argument('paths', nargs='*', metavar='PATH',
                    help='Output folders on Mountpoint-S3 mounts, or s3://bucket/prefix')
    ap.add_argument('--bucket', help='Bucket behind PATH when it cannot be found from the '
                                     'mount-s3 process (one PATH only)')
    ap.add_argument('--exposures', type=int, default=1000,
                    help='Scale the per-exposure estimate to this many exposures (1000)')
    ap.add_argument('--out-gb-per-exposure', type=float, default=None,
                    help='Output GB written per exposure (default: measured by --sizes, '
                         'else 0.1)')
    ap.add_argument('--sizes', action='store_true',
                    help='Walk each PATH and report bytes by folder and file type '
                         '(LIST requests only, no downloads)')
    ap.add_argument('--mast-file', metavar='FILENAME',
                    help='Re-measure MAST\'s data bucket and region from this file\'s '
                         'pre-signed URL (needs MAST_API_TOKEN)')
    args = ap.parse_args(argv)
    if args.bucket and len(args.paths) != 1:
        ap.error('--bucket needs exactly one PATH')

    info = instance_info()
    print('== This machine')
    if info is None:
        print('  IMDS unreachable (169.254.169.254 blocked or disabled): '
              'cannot auto-detect region, VPC, subnet, or route table')
        print('  if this machine IS on EC2 (e.g. a ParallelCluster node with IMDS off), '
              'the route and cost below are best-effort; pass --region/--bucket to pin them')
        net = {'error': 'IMDS unreachable'}
    else:
        print(f'  EC2 {info["instance_type"]} in {info["az"]} (region {info["region"]})')
        print(f'  VPC {info["vpc_id"]}, subnet {info["subnet_id"]}, public IPv4: '
              f'{info["public_ipv4"] or "none"}')
        net = network_facts(info)
        if net['error']:
            print(f'  route table / VPC endpoints: unknown ({net["error"]})')
        else:
            route = {'nat': 'NAT gateway', 'igw': 'internet gateway'}.get(
                net['default_route'], net['default_route'] or 'none')
            print(f'  route table {net["route_table"]}: default route via {route}')
            if net['s3_endpoints']:
                for e in net['s3_endpoints']:
                    print(f'  S3 {e["type"].lower()} endpoint {e["id"]}'
                          f'{" (private DNS)" if e["private_dns"] else ""}'
                          f'{"" if e["applies"] else " — not on this subnet"}')
            else:
                print('  no S3 VPC endpoint in this VPC')
    env_endpoint = os.environ.get('AWS_ENDPOINT_URL_S3') or os.environ.get('AWS_ENDPOINT_URL')

    rows = []
    mast_bucket, mast_region = MAST_DATA_BUCKET, MAST_DATA_REGION
    if args.mast_file:
        try:
            mast_bucket, mast_region = mast_data_bucket(args.mast_file)
        except Exception as e:
            _log(f'MAST probe failed ({type(e).__name__}: {e}); using {MAST_DATA_REGION}')
    c = classify(info, net, mast_region, own_bucket=False, upload=False)
    in_gb = MAST_GB_PER_SCA * N_SCA
    rows.append(('MAST inputs (read)', f'{mast_bucket} ({mast_region})', c, in_gb))

    mounts = []
    try:
        with open('/proc/self/mountinfo') as f:
            mounts = parse_mountinfo(f.read())
    except OSError:
        pass
    procs = mount_s3_processes()
    print('\n== Output paths')
    if not args.paths:
        print('  none given (pass the output folder, e.g. /mnt/roman-science-*/...)')
    for path in args.paths:
        bucket, key, mount = bucket_for_path(path, mounts, procs)
        if args.bucket:
            bucket = args.bucket
        if mount and 'file_cache_id' in mount:
            print(f'  {path}: AWS File Cache / S3-backed NFS gateway '
                  f'{mount["file_cache_id"]} at {mount["dir"]} '
                  f'(fstype {mount["fstype"]}, source {mount["source"]})')
            print('    backing S3 bucket + region not visible from the mount; '
                  'traffic cost depends on where that bucket lives '
                  '(pass --bucket BUCKET to resolve, or check `aws fsx describe-file-caches`)')
            if args.sizes:
                _print_sizes(path)
            if not args.bucket:
                continue
            endpoint = env_endpoint
        elif mount:
            opts = mount['options']
            print(f'  {path}: Mountpoint-S3 mount {mount["dir"]}'
                  + (f', bucket {bucket}' if bucket else ', bucket unknown (use --bucket)'))
            if opts:
                shown = ' '.join(k if v is True else f'{k} {v}' for k, v in sorted(opts.items()))
                print(f'    mount-s3 options: {shown}')
                if '--cache' not in opts:
                    print('    no --cache: every re-read (roman-catalog, roman-trend, '
                          '--stack-dir, --from-tiles) downloads the file again')
            endpoint = opts.get('--endpoint-url')
        elif bucket:
            print(f'  {path}: bucket {bucket}, prefix {key or "/"}')
            endpoint = env_endpoint
        else:
            print(f'  {path}: not an S3 mount (local or network disk; no S3 traffic)')
            if args.sizes:
                _print_sizes(path)
            continue
        region = bucket_region(bucket) if bucket else None
        print(f'    bucket region: {region or "unknown"}')
        out_gb = args.out_gb_per_exposure
        if args.sizes and not path.startswith('s3://'):
            measured = _print_sizes(path)
            out_gb = measured if out_gb is None else out_gb
        if out_gb is None:
            out_gb = 0.1
        c = classify(info, net, region, own_bucket=True, upload=True, endpoint_url=endpoint)
        rows.append((f'outputs → {path} (write)', f'{bucket} ({region})', c, out_gb))

    print(f'\n== Cost per exposure and per {args.exposures} exposures '
          f'(us-east list prices; your bill is the reference)')
    for label, where, c, gb in rows:
        print(f'  {label}')
        print(f'    bucket {where}; path: {c["path"]}')
        if c['payer_note']:
            print(f'    {c["payer_note"]}')
        lo = _money(c['per_gb'], gb * args.exposures)
        hi = _money(c['per_gb_max'], gb * args.exposures)
        print(f'    {gb:.2f} GB/exposure × {_rate(c)}/GB → {args.exposures} exposures: '
              f'{lo if lo == hi else lo + " to " + hi}')
        if c['fix']:
            print(f'    fix: {c["fix"]}')
    print('\nThe client library does not change these numbers: Mountpoint, boto3, s3fs and '
          'the AWS CLI\nuse the same S3 endpoints, so the route table decides the path. '
          'Inputs are read again\nby every tool that streams the same exposure '
          '(roman-phot, roman-fits --stack, roman-mosaic, ...).')
    return 0


if __name__ == '__main__':
    sys.exit(main())
