"""finds.csv, database lines, Golly files and the picture of the named ships, all from the table written by verify.py.
usage: python make_outputs.py CHECKED.csv DATA_DIR"""
import sys,csv,zipfile
from verify import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
NAMES={(2,2,5):"Julian's Bishop",(3,0,4):"Julian's Rook",(7,0,8):"Julian's Chariot"}
rows=list(csv.DictReader(open(sys.argv[1],encoding='utf8'))); db=database(sys.argv[2]); out=[]; lines=[]; z=zipfile.ZipFile('julian_ships.zip','w',zipfile.ZIP_DEFLATED); fig=[]
for r in rows:
    k=(int(r['dx']),int(r['dy']),int(r['period'])); B,S=parse_rule(r['rule_min']); c=parse_rle(r['rle']); a=analyse(c,B,S)
    ph=[c]
    for _ in range(k[2]): ph.append(step(ph[-1],B,S))
    s0,o0=norm(ph[0]); s1,o1=norm(ph[-1]); assert s0==s1 and (o1[0]-o0[0],o1[1]-o0[1])==k[:2] and len(c)==int(r['cells'])==min(map(len,ph)) # heads E, SE or between, smallest phase
    Bx,Sx=parse_rule(r['rule_max']); assert analyse(c,Bx,Sx) and analyse(c,Bx,Sx)['pop']==len(c)               # the largest rule works too
    same=[q for q in db if q[0]*k[2]==k[0]*q[2] and q[1]*k[2]==k[1]*q[2]]; nm=NAMES.get(k,'')
    out.append(dict(name=nm,speed='(%d,%d)c/%d'%k,period=k[2],cells=len(c),max_cells=max(map(len,ph)),box=r['box'],status_5s=r['status_5s'],cells_5s=r['known_cells'],velocity_in_5s_at_any_period='yes' if same else 'no',rule_min=r['rule_min'],rule_max=r['rule_max'],rules_it_works_in=2**(len(Bx-B)+len(Sx-S)),rle=r['rle']))
    lines.append(f"{len(c)}, {r['rule_min']}, {k[0]}, {k[1]}, {k[2]}, {r['rle']}")
    t=f"#N {nm or 'unnamed'} (%d,%d)c/%d, {len(c)} cells\n#C Range-2 outer-totalistic rule. Works in every rule from {r['rule_min']} to {r['rule_max']}.\nx = {max(x for x,y in c)+1}, y = {max(y for x,y in c)+1}, rule = {r['rule_min']}\n{r['rle']}\n"%k
    z.writestr((nm.lower().replace("'",'').replace(' ','_') or 'ship_%d_%d_c%d'%k)+'.rle',t)
    if nm: fig.append((nm,k,ph,r['rule_min']))
    if k==(2,2,5): open('julians_bishop.rle','w',newline='\n').write(t)
z.close(); w=csv.DictWriter(open('finds.csv','w',newline='',encoding='utf8'),out[0]); w.writeheader(); w.writerows(out); open('lines_5s.txt','w',newline='\n').write('\n'.join(lines)+'\n')
fig.sort(key=lambda t:list(NAMES).index(t[1])); n=max(len(f[2]) for f in fig); F,ax=plt.subplots(len(fig),n,figsize=(1.75*n,2.35*len(fig)+.3),squeeze=False,facecolor='white')
for i,(nm,k,ph,rule) in enumerate(fig):
    al=set().union(*ph); x0,x1=min(x for x,y in al)-1,max(x for x,y in al)+1; y0,y1=min(y for x,y in al)-1,max(y for x,y in al)+1; L=max(x1-x0,y1-y0)+1; cx,cy=(x0+x1)/2,(y0+y1)/2
    for j in range(n):
        q=ax[i][j]; q.set_xticks([]); q.set_yticks([])
        if j>=len(ph): q.axis('off'); continue
        for x,y in ph[0]: q.add_patch(plt.Rectangle((x-.5,y-.5),1,1,fc='#f4c9a0',ec='none'))
        for x,y in ph[j]: q.add_patch(plt.Rectangle((x-.44,y-.44),.88,.88,fc='#1f3b73' if 0<j<len(ph)-1 else '#c2410c',ec='none'))
        q.set_xlim(cx-L/2,cx+L/2); q.set_ylim(cy+L/2,cy-L/2); q.set_aspect('equal'); q.set_title(f'{j}: {len(ph[j])} cells',fontsize=8.5)
    ax[i][0].text(0,1.17,f"{nm}   ({k[0]},{k[1]})c/{k[2]}   rule {rule}",transform=ax[i][0].transAxes,fontsize=10.5,fontweight='bold',ha='left')
F.subplots_adjust(left=.01,right=.99,top=.90,bottom=.02,hspace=.42,wspace=.06); F.savefig('named_ships.png',dpi=130); print(len(out),'finds;',[f[0] for f in fig])
