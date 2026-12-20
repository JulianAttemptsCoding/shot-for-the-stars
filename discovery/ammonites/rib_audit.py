"""Audit projected curvature in four fossil photographs. Does not infer taxonomy."""
import os
import hashlib
import requests
import csv
from itertools import product
from scipy.spatial import ConvexHull
from scipy.spatial.distance import pdist
import pymupdf as pm
import numpy as np,cv2
from scipy.ndimage import map_coordinates, gaussian_filter
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from pathlib import Path
import math
from functools import lru_cache
fields={'15B2':(23,888,174),'18C':(26,200,245),'15A1':(23,156,106),'18A2':(26,381,739),'18B2':(26,320,527)}
@lru_cache(None)
def plate(pg):
 with pm.open(HERE/'app50-653.pdf') as doc:
  page=doc[pg];iid=page.get_images()[0][0]
  im=cv2.imdecode(np.frombuffer(doc.extract_image(iid)['image'],np.uint8),0).astype(float)
  dx,_,_,dy,_,_=page.get_image_info()[0]['transform']
  assert dx>0 and dy<0
  bar,=[d['rect'] for d in page.get_drawings() if d['rect'].width>15]
  scale=bar.width*np.array([im.shape[1]/dx,im.shape[0]/-dy])/10
 return im,scale

HERE=Path(__file__).resolve().parent
URL="https://www.app.pan.pl/archive/published/app50/app50-653.pdf"
HASH='7fe36dffcac4f5033876076b95c0d2f551267e18df4a82ff81f84629feff9e40'
# Native x right, positive y points UP on the printed PDF. The chosen 60 degree
# windows avoid missing outer whorls and the large aperture gap in 15A1.
windows={'18C':(210,270),'15B2':(125,185),'18A2':(120,180),'15A1':(40,100),'18B2':(195,255)}
def fetch():
    p=HERE/'app50-653.pdf'
    if not p.exists():
        data=requests.get(URL,timeout=60)
        data.raise_for_status()
        assert hashlib.sha256(data.content).hexdigest()==HASH
        p.write_bytes(data.content)
    assert hashlib.sha256(p.read_bytes()).hexdigest()==HASH

def tensor(im,scale,blur,integrate):
    """Doubled angle of the direction along local ridges from the by-pixel gradient tensor."""
    gx=gaussian_filter(im,blur,order=(0,1))*scale[0]
    gy=gaussian_filter(im,blur,order=(1,0))*scale[1]
    def avg(a):
        return gaussian_filter(a,integrate)
    xx,yy,xy=avg(gx*gx),avg(gy*gy),avg(gx*gy)
    return yy-xx,-2*xy,xx+yy

@lru_cache(maxsize=6)
def real_tensor(pg,blur,integrate):
    return tensor(*plate(pg),blur,integrate)

def trace(t,center,scale,angle,start,span=9.,limit=.2):
    # Follow both directions from halfway along the requested radial range.
    # Re-evaluate local directions every 0.25 mm in the shell plane.
    def slopes(xy):
        pix=(xy*scale+center).T[::-1]
        u,v,p=[map_coordinates(a,pix,order=1,mode='constant') for a in t]
        phi=.5*np.arctan2(v,u)-np.arctan2(xy[:,1],xy[:,0])
        slope=np.tan(phi)
        good=(np.hypot(u,v)>limit*p)&(p>1e-6)&(np.abs(slope)<1.3)
        return np.clip(slope,-1.3,1.3),good
    def points(r,angle):
        return r*np.column_stack([np.cos(angle),np.sin(angle)])
    mid=start+span/2
    pieces=[]
    oks=[]
    for sign in (-1,1):
        dr=sign*span/36
        a=np.radians(angle)
        r=mid
        pos=[points(r,a)]
        ok=[]
        for _ in range(18):
            slope,good=slopes(pos[-1])
            a+=dr*slope/r
            r+=dr
            pos.append(points(r,a))
            ok.append(good)
        pieces.append(np.stack(pos))
        oks.append(np.stack(ok))
    line=np.concatenate((pieces[0][:0:-1],pieces[1]))
    valid=np.concatenate((oks[0][::-1],oks[1]))
    d=line[-1]-line[0]
    dist=np.linalg.norm(d,axis=1)
    # Largest displacement perpendicular to the chord, divided by chord length.
    offset=((line-line[0])*np.column_stack([-d[:,1],d[:,0]])).sum(-1)/dist**2
    score=np.abs(offset).max(0)
    # A single large gap can produce a false bend. Keep tracks with <1 mm
    # consecutive invalid steps and >= 80% coherent directions overall.
    ok=(valid.mean(0)>=.8)&np.logical_or.reduce([valid[j:j+33] for j in range(4)]).all(0)
    return line,score,ok

def measure(key,lo=10.,blur=1.2,integrate=4,ox=0,oy=0,shift=0,limit=.2,width=60):
    pg,x,y=fields[key]
    _,scale=plate(pg)
    center=np.array([x+ox,y+oy])
    mid=sum(windows[key])/2+shift
    angles=mid+np.arange(-width//2,width//2+1)
    t=real_tensor(pg,blur,integrate)
    line,s,ok=trace(t,center,scale,angles,lo,limit=limit)
    return line*scale+center,s,ok

def feret(key):
    pg,x,y=fields[key]
    im,scale=plate(pg)
    # Photo background is black. A separate mask per threshold tests the
    # segmentation. The Polish candidate remains in its matrix so skip it.
    for threshold in (25,40,55):
        _,mask=cv2.connectedComponents((im>threshold).astype(np.uint8))
        box=mask[max(y-70,0):y+70,max(x-70,0):x+70]
        lbl=np.bincount(box.ravel())[1:].argmax()+1
        points=np.argwhere(mask==lbl)[:,::-1]/scale
        hull=ConvexHull(points)
        yield round(pdist(points[hull.vertices]).max(),2)

def validate():
    # Circularly unroll synthetic ridges of known bend and subject them to
    # intensity inversion, reflection, rotation and anisotropic projection.
    y,x=np.mgrid[-200:201,-200:201]/7.3
    data=[]
    for project,rot,invert,mirror in [(1.,0,1,1),(1.,61,-1,1),(1.,-30,1,-1),(.82,10,-1,-1)]:
        xr=x*np.cos(np.deg2rad(rot))+y*np.sin(np.deg2rad(rot))
        yr=(y*np.cos(np.deg2rad(rot))-x*np.sin(np.deg2rad(rot)))*mirror/project
        for bend in [0.,.0035,.006]:
            w=np.arctan2(yr,xr)-bend*(np.hypot(xr,yr)-14.5)**2
            im=125+invert*90*np.cos(25*w)
            t=tensor(im,np.array([7.3,7.3]),1.2,4.)
            _,s,ok=trace(t,[200,200],[7.3,7.3],np.arange(360),10)
            print('Synthetic projected axis ratio, bend, retained',project,bend,round(float(ok.mean()),4))
            # Fail on loss under rigid motions. Tilt is deliberately a stress
            # test: retain and report its failures instead of assuming invariance.
            if project==1.:
                assert ok.mean()>.95
            else:
                assert ok.any()
            data.append(float(np.median(s[ok])))
        assert data[-3]<.015 and .07<data[-2]<data[-1]
    print('Synthetic straight/moderate/strong',np.round(data,4))

def visual():
    fig,axes=plt.subplots(2,2,figsize=(8.5,7.6),layout='constrained')
    for key,ax in zip(windows,axes.flat):
        pg,x,y=fields[key]
        im,scale=plate(pg)
        ax.imshow(im,origin='lower',cmap='gray',vmin=0,vmax=255)
        line,s,ok=measure(key)
        ax.scatter([x],[y],marker='+',s=60,c='#ffca58')
        for i in range(0,len(s),3):
            ax.plot(*line[:,i].T,color=('#12e6c4' if ok[i] else '#ffa75f'),lw=1,alpha=.85)
        ax.set_xlim(x-183,x+183)
        ax.set_ylim(max(0,y-169) if key=='15A1' else y-169,min(y+169,300) if key=='18C' else y+169)
        ax.set_axis_off()
        ax.set_title(f'Fig. {key}    {ok.sum()}/{len(ok)} accepted    {('median %.3f'%np.median(s[ok])) if ok.sum()>=15 else 'insufficient'}',size=11)
    fig.suptitle('Projected texture paths at 10–19 mm radius',size=16)
    fig.supxlabel('Teal  accepted      Orange  rejected      +  estimated coil center\nPhotographs from Machalski (2005), Figs 15 and 18. Lines sample local texture every 3°.',fontsize=10)
    fig.savefig('audit.png',dpi=140)
    plt.close(fig)


@lru_cache(maxsize=6)
def curvature(pg,b,h):
    """Curvature of coherent texture, measured locally in inverse mm."""
    im,scale=plate(pg)
    u,v,energy=real_tensor(pg,b,h)
    phi=np.arctan2(v,u)/2
    # Differentiate doubled angles via unit-vector components to avoid phase wraps.
    ca,sa=np.cos(2*phi),np.sin(2*phi)
    k=0.
    for axis,f,vec in [(1,scale[0],np.cos(phi)),(0,scale[1],np.sin(phi))]:
        k+=.5*f*vec*(ca*np.gradient(sa,axis=axis)-sa*np.gradient(ca,axis=axis))
    coherence=np.hypot(u,v)/np.maximum(energy,1e-12)
    return np.abs(k),coherence,phi

def differential(key,lo,b,h,dx,dy,sh,cut):
    pg,x,y=fields[key]
    im,scale=plate(pg)
    curv,quality,phi=curvature(pg,b,h)
    a=np.radians(np.arange(-30,31)+np.mean(windows[key])+sh)
    rr=np.arange(lo,lo+9.01,.2)[:,None]
    xx=np.rint(x+dx+scale[0]*np.cos(a)*rr).astype(int)
    yy=np.rint(y+dy+scale[1]*np.sin(a)*rr).astype(int)
    inside=(yy>=0)&(yy<im.shape[0])&(xx>=0)&(xx<im.shape[1])
    pix=yy.clip(0,im.shape[0]-1),xx.clip(0,im.shape[1]-1)
    good=inside&(quality[pix]>=cut+.2)&(np.abs(np.cos(phi[pix]-a))>.7)
    # Explicit conservative rectangular exclusions for gaps and surface loss.
    if key=='15A1':
        good&=(yy>163)
    elif key=='18A2':
        good&=~((xx>334)&(yy>800))
    elif key=='18C':
        good&=~((xx<118)&(yy>194))
    elif key=='15B2':
        good&=~((xx>830)&(yy>235))
    valid=good.mean()
    return round(valid,4),round(float(np.median(curv[pix][good])),5) if valid>=.25 else np.nan


def main():
    os.chdir(HERE)
    fetch()
    validate()
    for k in windows:
        print(k,plate(fields[k][0])[1].round(3),list(feret(k)) if k!='18C' else 'matrix')
    visual()
    rows=[]
    for low,(b,h),(dx,dy),sh,cut in product([10.,8.,12.],[(1.2,4.),(.9,3.),(1.6,5.)],
        [(0,0),(-7,0),(7,0),(0,-7),(0,7)],[0,-10,10],[.2,.3]):
        row=dict(lo=low,gradient=b,tensor=h,dx=dx,dy=dy,shift=sh,min_coherence=cut)
        for k in windows:
            _,s,ok=measure(k,low,b,h,dx,dy,sh,cut)
            row[k+'_coverage'],row[k+'_local']=differential(k,low,b,h,dx,dy,sh,cut)
            row[k+'_count']=int(ok.sum())
            row[k]=round(float(np.median(s[ok])),6) if ok.sum()>=15 else np.nan
        rows.append(row)
    with open('sensitivity.csv','w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print('Base',rows[0])
    for k1,k2 in [('18C','15B2'),('18A2','15A1'),('18C_local','15B2_local'),('18A2_local','15A1_local')]:
        for lo in [0.,8.,10.,12.]:
            dif=np.array([row[k1]-row[k2] for row in rows if not lo or row['lo']==lo])
            valid=dif[np.isfinite(dif)]
            print(k1,k2,'inner r',lo,len(valid),len(dif),'higher',sum(valid>0),'diff range,median',np.round(np.percentile(valid,[0,50,100]),5) if len(valid) else '-')

if __name__=='__main__':
    main()
