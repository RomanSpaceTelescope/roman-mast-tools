import json, re, sys
src = open(sys.argv[1]).read()
cells = []
for blk in re.split(r'^# %%', src, flags=re.M)[1:]:
    head, _, body = blk.partition('\n')
    body = body.strip('\n')
    if head.strip() == '[markdown]':
        lines = [l[2:] if l.startswith('# ') else l.lstrip('#') for l in body.split('\n')]
        cells.append(dict(cell_type='markdown', metadata={}, source='\n'.join(lines)))
    else:
        cells.append(dict(cell_type='code', metadata={}, execution_count=None, outputs=[], source=body))
for c in cells:
    s = c['source'].split('\n'); c['source'] = [l + '\n' for l in s[:-1]] + s[-1:]
nb = dict(cells=cells, metadata=dict(kernelspec=dict(display_name='roman-mast-tools', language='python', name='python3')),
          nbformat=4, nbformat_minor=5)
for i, c in enumerate(nb['cells']): c['id'] = f'cell-{i}'
json.dump(nb, open(sys.argv[2], 'w'), indent=1)
