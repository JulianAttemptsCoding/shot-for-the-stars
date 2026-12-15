import tarfile, requests
from pathlib import Path
def models(target):
    for key in ['PanSTARRS','UBVRIplus']:
        dest=target/(key+'.txz')
        url='https://mist.science/data/tarballs_v1.2/MIST_v1.2_vvcrit0.4_'+key+'.txz'
        if all((target/(key+m+'.cmd')).exists() for m in ['m0.50','m0.25','p0.00','p0.25']):continue
        if not dest.exists():
            r=requests.get(url,timeout=180)
            r.raise_for_status()
            assert r.content.startswith(b'\xfd7zXZ')
            dest.write_bytes(r.content)
            del r
        with tarfile.open(dest,'r|xz') as tar:
            for member in tar:
                if member.name.endswith('.iso.cmd') and not Path(member.name).name.startswith('._'):
                    for metal in ['m0.50','m0.25','p0.00','p0.25']:
                        if '_feh_'+metal+'_' in member.name:
                            f=target/(key+metal+'.cmd')
                            f.write_bytes(tar.extractfile(member).read())
                            print(f,flush=True)

def additional(download,target):
    for k,s in [('lrs',''),('mrs','med')]:
        url='https://lamost.org/dr12/v1.1/'+s+'voservice/conesearch'
        download(url,target/(k+'.xml'),params=dict(RA=19.3029569,DEC=68.1296113,SR=.3),allowed=[b'<?xml',b'<VOTABLE'])
    models(target)
