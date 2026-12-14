import requests,concurrent.futures,json
ids='10.7554/eLife.79940 10.1158/0008-5472.CAN-24-3753 10.1016/j.ccell.2022.07.002 10.1186/gb-2010-11-3-r25 10.1093/nar/gks461 10.1016/j.cels.2015.12.004 10.1186/gb-2014-15-2-r29 10.1093/nar/gkv007 10.1093/bioinformatics/btp616 10.1093/nar/gkw279 10.1056/NEJMoa1614359 10.1056/NEJMoa1902688 10.1016/S0140-6736(19)32050-5 10.1182/blood-2016-08-733196 10.1182/blood.2022016867 10.1016/j.cell.2019.01.031 10.1038/s41588-021-00905-7 10.1038/s41586-018-0623-z 10.1056/NEJMoa1516192 10.1056/NEJMra1406184 10.1136/bmj.326.7382.219 10.1038/nature11912 10.1016/j.cell.2020.05.029 10.1073/pnas.0506580102 10.1111/j.2517-6161.1995.tb02031.x 10.1186/gb-2003-4-10-r70 10.1038/s41591-020-0844-1 10.1016/j.ccell.2019.12.001'.split()
def get(i):
 for base in ['https://api.crossref.org/works/','https://api.crossref.org/works/']:
  try:
   j=requests.get(base+i,timeout=6).json()['message'];return dict(doi=j['DOI'],title=j['title'][0],authors='; '.join(a.get('family','')+', '+a.get('given','') for a in j['author']),first=j['author'][0]['family'],year=j['published']['date-parts'][0][0],journal=j['container-title'][0],volume=j.get('volume',''),pages=j.get('page',j.get('article-number','')))
  except Exception:pass
with concurrent.futures.ThreadPoolExecutor(5) as ex:r=[j for j in ex.map(get,ids) if j];
json.dump(r,open('phase5b/refs.json','w'),indent=2);print('\n'.join(f"{j['first']} {j['year']} {j['title']}" for j in r))
