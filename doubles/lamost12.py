"""Re-run public LAMOST DR12 combined cone searches, with positive controls."""
import csv
from pathlib import Path
import requests
from bs4 import BeautifulSoup
from urllib.parse import urljoin
import re
def query(ra,dec,medium=False,radius=60):
 u='https://lamost.org/dr12/v2.0/'+('medcas/search' if medium else 'search')
 with requests.Session() as client:
  s=BeautifulSoup(client.get(u,timeout=15).content,'html.parser')
  form=s.select_one('form')
  p=dict(csrf_token=form.select_one('input[name=csrf_token]')['value'],pos_group=form.select_one('[name=pos_group] option')['value'],showcol=[x['value'] for x in form.select('input[name=showcol][checked]')])
  p.update({'pos.type':'cone','pos.racenter':str(ra),'pos.deccenter':str(dec),'pos.radius':str(radius)})
  r=client.post(urljoin(u,form['action'].strip()),data=p,headers={'Referer':u},timeout=25)
  r.raise_for_status()
  url=re.search(r'url:"([^"]+/result\?sqlid=\d+&output.fmt=dbgrid&)"',r.text).group(1)
  data=client.post(urljoin(u,url),data=dict(page=1,rows=40),headers={'Referer':r.url},timeout=30)
  data.raise_for_status()
  rows=data.json()['rows']
  for row in rows:
   assert float(row['inputobjs_input_ra'])==ra
   assert float(row['inputobjs_input_dec'])==dec
   assert 0<=row['inputobjs_dist_arcsec']<=radius
  return rows

def run():
 out=[]
 for medium in [False,True]:
  prefix='med_combined_' if medium else 'combined_'
  control=(79.490631,54.044199)
  if medium:
   first=query(290.,44.,True,1800)[0]
   control=float(first[prefix+'ra']),float(first[prefix+'dec'])
  for field,(ra,dec) in [('control',control),('07351-1212',(113.77813192,-12.20947425)),('05178+5402',(79.4724,54.0337))]:
   rows=query(ra,dec,medium)
   nearest=min(rows,key=lambda r:r['inputobjs_dist_arcsec'],default={})
   distance=nearest.get('inputobjs_dist_arcsec')
   if field=='control':
    assert distance is not None and distance<1
   else:
    assert len(rows)<40
   out.append(dict(survey='MRS' if medium else 'LRS',field=field,ra=ra,dec=dec,
                   radius_arcsec=60,returned=len(rows),nearest_arcsec=distance,
                   nearest_obsid=nearest.get(prefix+'obsid'),within_10_arcsec=sum(r['inputobjs_dist_arcsec']<=10 for r in rows)))
 with Path(__file__).with_name('lamost12.csv').open('w',newline='') as dst:
  writer=csv.DictWriter(dst,fieldnames=list(out[0]),lineterminator='\n')
  writer.writeheader()
  writer.writerows(out)
if __name__=='__main__':
 run()
