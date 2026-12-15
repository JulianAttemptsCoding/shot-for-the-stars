from gaia4 import *
import io
def portion(url,size,first,last):
 assert 0<=first<=last<size
 name=root/(url.split('/')[-1]+f'_{first}_{last}')
 if name.exists():return name.read_bytes()
 r=requests.get(url,headers={'Range':f'bytes={first}-{last}'},timeout=65,stream=True)
 assert r.status_code==206 and r.headers['Content-Range']==f'bytes {first}-{last}/{size}',(r.status_code,r.headers.get('Content-Range'))
 data=r.content
 assert len(data)==1+last-first
 name.write_bytes(data)
 return data
