import re,json
def bind(text,grid):
 top=json.loads((grid/'topology.json').read_text())
 ids={n:v['id'] for k in ['cells','faces'] for n,v in top[k].items()}
 block='(ni ('+''.join(f'({z} {n})' for n,z in ids.items())+'))'
 text,count=re.subn(r'^\(ni \(\(.*$',block,text,flags=re.M)
 assert count==1
 items=[(k,z) for k,z in ids.items() if k in top['faces'] and top['faces'][k]['zoneType'] in (3,5,7)]
 surf='(cx-surface-list #('+' '.join(f'({j} ((zid {z}) (type zone-surf) (name {k}) (status susp) (facet-info (0 0 0 0))))' for j,(k,z) in enumerate(items))+'))'
 text=re.sub(r'^\(cx-surface-list .*$',surf,text,flags=re.M)
 return text
