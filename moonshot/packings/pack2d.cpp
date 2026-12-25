// Basin-hopping packer for equal or unequal circles in a convex container (half-planes and arcs centred on the origin).
// Units: radii are fixed (equal circles: 1/2), the container is scaled by s; the packing radius in the unit container is rho/s.
// usage: pack2d <job file>
// job file lines:  key value...   (see main)
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstring>
#include <vector>
#include <array>
#include <cstdint>
#include <string>
#include <algorithm>
#include <chrono>
#include <random>
#include <fstream>
#include <sstream>
#include <iostream>
using namespace std;
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
typedef double D;
static double now(){ return chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count(); }

struct Rng{ uint64_t s[4]; static uint64_t rotl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
  void seed(uint64_t z){ for(int i=0;i<4;i++){ z+=0x9e3779b97f4a7c15ULL; uint64_t x=z; x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL; x=(x^(x>>27))*0x94d049bb133111ebULL; s[i]=x^(x>>31);} }
  uint64_t next(){ uint64_t r=rotl(s[1]*5,7)*9,t=s[1]<<17; s[2]^=s[0]; s[3]^=s[1]; s[1]^=s[2]; s[0]^=s[3]; s[2]^=t; s[3]=rotl(s[3],45); return r; }
  D u(){ return (next()>>11)*(1.0/9007199254740992.0); }
  int i(int n){ return (int)(u()*n); }
  D g(){ D a=u(),b=u(); return sqrt(-2*log(a+1e-300))*cos(6.283185307179586*b); } } R;

// ---------- container: x with nx*x+ny*y <= s*a - rho ; |x| <= s*Rc - rho (if Rc>0)
struct Box{ vector<D> nx,ny,a; D Rc=0; D area=0; vector<D> vx,vy; } B;
int N; vector<D> rho; D rmax_; bool equal_=true;

struct Pair{ int i,j; D l; };
vector<Pair> pl; vector<D> xl; D skin=0.35; long neval=0,nbuild=0;
static void build(const D*x,D cut){ // all pairs with d < ri+rj+cut
  pl.clear(); nbuild++;
  static vector<int> head,nxt; D cs=2*rmax_+cut; D mx=1e9,my=1e9,Mx=-1e9,My=-1e9;
  if(N<60){ for(int i=0;i<N;i++) for(int j=i+1;j<N;j++){ D dx=x[2*i]-x[2*j],dy=x[2*i+1]-x[2*j+1],l=rho[i]+rho[j]+cut; if(dx*dx+dy*dy<l*l) pl.push_back({i,j,rho[i]+rho[j]}); } }
  else{
    for(int i=0;i<N;i++){ mx=min(mx,x[2*i]);Mx=max(Mx,x[2*i]);my=min(my,x[2*i+1]);My=max(My,x[2*i+1]); }
    int nx=max(1,(int)((Mx-mx)/cs)+1),ny=max(1,(int)((My-my)/cs)+1); if((long)nx*ny>4L*N+1000){ nx=ny=1; }
    head.assign(nx*ny,-1); nxt.assign(N,-1); static vector<int> cx,cy; cx.resize(N); cy.resize(N);
    for(int i=0;i<N;i++){ cx[i]=nx==1?0:min(nx-1,(int)((x[2*i]-mx)/cs)); cy[i]=ny==1?0:min(ny-1,(int)((x[2*i+1]-my)/cs)); int c=cy[i]*nx+cx[i]; nxt[i]=head[c]; head[c]=i; }
    for(int i=0;i<N;i++) for(int v=max(0,cy[i]-1);v<=min(ny-1,cy[i]+1);v++) for(int u=max(0,cx[i]-1);u<=min(nx-1,cx[i]+1);u++)
      for(int j=head[v*nx+u];j>=0;j=nxt[j]) if(j>i){ D dx=x[2*i]-x[2*j],dy=x[2*i+1]-x[2*j+1],l=rho[i]+rho[j]+cut; if(dx*dx+dy*dy<l*l) pl.push_back({i,j,rho[i]+rho[j]}); }
  }
  xl.assign(x,x+2*N);
}
static inline bool stale(const D*x){ D m=0; for(int i=0;i<2*N;i+=2){ D a=x[i]-xl[i],b=x[i+1]-xl[i+1]; m=max(m,a*a+b*b);} return 4*m>skin*skin; }

// energy at fixed scale s
static D energy(const D*x,D*g,D s){ neval++;
  if(stale(x)) build(x,skin);
  D E=0; memset(g,0,sizeof(D)*2*N);
  for(const Pair&p:pl){ D dx=x[2*p.i]-x[2*p.j],dy=x[2*p.i+1]-x[2*p.j+1],d2=dx*dx+dy*dy; if(d2<p.l*p.l){ D d=sqrt(d2)+1e-300,o=p.l-d; E+=o*o; D f=-2*o/d; g[2*p.i]+=f*dx; g[2*p.i+1]+=f*dy; g[2*p.j]-=f*dx; g[2*p.j+1]-=f*dy; } }
  int ne=B.nx.size();
  for(int e=0;e<ne;e++){ D nx=B.nx[e],ny=B.ny[e],a=s*B.a[e]; for(int i=0;i<N;i++){ D o=nx*x[2*i]+ny*x[2*i+1]-a+rho[i]; if(o>0){ E+=o*o; g[2*i]+=2*o*nx; g[2*i+1]+=2*o*ny; } } }
  if(B.Rc>0) for(int i=0;i<N;i++){ D d2=x[2*i]*x[2*i]+x[2*i+1]*x[2*i+1],l=s*B.Rc-rho[i]; if(l<0) l=0; if(d2>l*l){ D d=sqrt(d2)+1e-300,o=d-l; E+=o*o; g[2*i]+=2*o*x[2*i]/d; g[2*i+1]+=2*o*x[2*i+1]/d; } }
  return E; }

// ---------- generic L-BFGS
template<class F> static D lbfgs(F&&f,vector<D>&x,int maxit,D gtol,D Estop,int*itout=nullptr){
  const int M=8; int n=x.size(); static vector<D> g,gn,xn,d,S[8],Y[8]; static D rh[8]; g.resize(n);gn.resize(n);xn.resize(n);d.resize(n); for(int k=0;k<M;k++){S[k].resize(n);Y[k].resize(n);} D al[8];
  D E=f(x.data(),g.data()); int cnt=0,it=0; D gam=0.25; int slow=0;
  for(;it<maxit;it++){
    D gg=0; for(int i=0;i<n;i++) gg+=g[i]*g[i]; if(gg<gtol*gtol||E<Estop) break;
    for(int i=0;i<n;i++) d[i]=-g[i];
    int m=min(cnt,M);
    for(int k=0;k<m;k++){ int c=(cnt-1-k)%M; D a=0; const D*sp=S[c].data(),*yp=Y[c].data(); for(int i=0;i<n;i++) a+=sp[i]*d[i]; a*=rh[c]; al[c]=a; for(int i=0;i<n;i++) d[i]-=a*yp[i]; }
    for(int i=0;i<n;i++) d[i]*=gam;
    for(int k=m-1;k>=0;k--){ int c=(cnt-1-k)%M; D b=0; const D*sp=S[c].data(),*yp=Y[c].data(); for(int i=0;i<n;i++) b+=yp[i]*d[i]; b*=rh[c]; D a=al[c]-b; for(int i=0;i<n;i++) d[i]+=a*sp[i]; }
    D gd=0,mx=0; for(int i=0;i<n;i++){ gd+=g[i]*d[i]; mx=max(mx,fabs(d[i])); }
    if(gd>=0){ cnt=0; gam=0.25; for(int i=0;i<n;i++) d[i]=-g[i]*gam; gd=-gg*gam; mx=0; for(int i=0;i<n;i++) mx=max(mx,fabs(d[i])); }
    D t=mx>0.3?0.3/mx:1.0; D En=0; int ls=0;
    for(;ls<20;ls++){ for(int i=0;i<n;i++) xn[i]=x[i]+t*d[i]; En=f(xn.data(),gn.data()); if(En<=E+1e-4*t*gd) break; D q=-gd*t*t/(2*(En-E-gd*t)); t=max(0.1*t,min(0.5*t,q)); }
    if(ls==20){ if(cnt==0) break; cnt=0; gam=0.25; continue; }
    int c=cnt%M; D sy=0,yy=0; for(int i=0;i<n;i++){ S[c][i]=xn[i]-x[i]; Y[c][i]=gn[i]-g[i]; sy+=S[c][i]*Y[c][i]; yy+=Y[c][i]*Y[c][i]; }
    if(sy>1e-14*yy){ rh[c]=1/sy; gam=sy/yy; cnt++; if(cnt>1000000*M) cnt=M+cnt%M; }
    D dE=E-En; x.swap(xn); g.swap(gn); E=En; if(dE<1e-13*fabs(E)+1e-32){ if(++slow>4) break; } else slow=0;
  }
  if(itout)*itout=it; return E; }

static D relax(vector<D>&x,D s,int maxit=600,D gtol=1e-9){ if((int)xl.size()!=2*N) xl.assign(2*N,1e9); build(x.data(),skin); return lbfgs([&](const D*a,D*g){return energy(a,g,s);},x,maxit,gtol,1e-24); }

// ---------- polish: minimise s subject to all constraints (augmented Lagrangian). returns true feasible scale
struct Con{ int t,i,j; D l,lam; }; // t=0 pair, 1 edge j, 2 arc
static D feasible_scale(const vector<D>&x){ // exact scale needed after enlarging so that all pairs are satisfied: r/s maximal for the given shape of configuration
  // scale centres by q so that min over pairs d/(ri+rj) = 1, then smallest container scale
  D q=0; for(int i=0;i<N;i++) for(int j=i+1;j<N;j++){ D dx=x[2*i]-x[2*j],dy=x[2*i+1]-x[2*j+1],l=rho[i]+rho[j],d2=dx*dx+dy*dy; if(l*l>q*q*d2) q=sqrt(l*l/d2); }
  D s=0; for(size_t e=0;e<B.a.size();e++) for(int i=0;i<N;i++) s=max(s,(q*(B.nx[e]*x[2*i]+B.ny[e]*x[2*i+1])+rho[i])/B.a[e]);
  if(B.Rc>0) for(int i=0;i<N;i++) s=max(s,(q*hypot(x[2*i],x[2*i+1])+rho[i])/B.Rc);
  return s; }
static D polish(vector<D>&x,D&s,int outer=14,D mu0=30,int inner=1500){
  vector<Con> C; vector<D> z(x); z.push_back(s); vector<D> bestx=x; D bests=feasible_scale(x);
  auto rebuild=[&](){ vector<Con> old=C; C.clear(); const D*a=z.data(); D cut=0.35;
    for(int i=0;i<N;i++) for(int j=i+1;j<N;j++){ D dx=a[2*i]-a[2*j],dy=a[2*i+1]-a[2*j+1],l=rho[i]+rho[j]; if(dx*dx+dy*dy<(l+cut)*(l+cut)) C.push_back({0,i,j,l,0}); }
    for(size_t e=0;e<B.a.size();e++) for(int i=0;i<N;i++) if(z[2*N]*B.a[e]-rho[i]-B.nx[e]*a[2*i]-B.ny[e]*a[2*i+1]<cut) C.push_back({1,i,(int)e,rho[i],0});
    if(B.Rc>0) for(int i=0;i<N;i++) if(z[2*N]*B.Rc-rho[i]-hypot(a[2*i],a[2*i+1])<cut) C.push_back({2,i,0,rho[i],0});
    if(!old.empty()){ // carry multipliers
      size_t k=0; auto key=[](const Con&c){ return ((long long)c.t<<40)|((long long)c.i<<20)|c.j; }; vector<pair<long long,D>> m; for(auto&c:old) if(c.lam>0) m.push_back({key(c),c.lam}); sort(m.begin(),m.end());
      for(auto&c:C){ auto it=lower_bound(m.begin(),m.end(),make_pair(key(c),-1.0)); if(it!=m.end()&&it->first==key(c)) c.lam=it->second; } (void)k; } };
  rebuild(); D mu=mu0; vector<D> z0=z;
  auto cval=[&](const Con&c,const D*a)->D{ if(c.t==0){ D dx=a[2*c.i]-a[2*c.j],dy=a[2*c.i+1]-a[2*c.j+1]; return sqrt(dx*dx+dy*dy)-c.l; } if(c.t==1) return a[2*N]*B.a[c.j]-c.l-B.nx[c.j]*a[2*c.i]-B.ny[c.j]*a[2*c.i+1]; return a[2*N]*B.Rc-c.l-hypot(a[2*c.i],a[2*c.i+1]); };
  auto phi=[&](const D*a,D*g)->D{ memset(g,0,sizeof(D)*(2*N+1)); D E=a[2*N]; g[2*N]=1;
    for(const Con&c:C){ 
      if(c.t==0){ D dx=a[2*c.i]-a[2*c.j],dy=a[2*c.i+1]-a[2*c.j+1],d=sqrt(dx*dx+dy*dy)+1e-300,v=c.lam-mu*(d-c.l); if(v>0){ E+=(v*v-c.lam*c.lam)/(2*mu); D f=-v/d; g[2*c.i]+=f*dx; g[2*c.i+1]+=f*dy; g[2*c.j]-=f*dx; g[2*c.j+1]-=f*dy; } else E-=c.lam*c.lam/(2*mu); }
      else if(c.t==1){ D nx=B.nx[c.j],ny=B.ny[c.j],h=a[2*N]*B.a[c.j]-c.l-nx*a[2*c.i]-ny*a[2*c.i+1],v=c.lam-mu*h; if(v>0){ E+=(v*v-c.lam*c.lam)/(2*mu); g[2*c.i]+=v*nx; g[2*c.i+1]+=v*ny; g[2*N]-=v*B.a[c.j]; } else E-=c.lam*c.lam/(2*mu); }
      else { D d=hypot(a[2*c.i],a[2*c.i+1])+1e-300,h=a[2*N]*B.Rc-c.l-d,v=c.lam-mu*h; if(v>0){ E+=(v*v-c.lam*c.lam)/(2*mu); g[2*c.i]+=v*a[2*c.i]/d; g[2*c.i+1]+=v*a[2*c.i+1]/d; g[2*N]-=v*B.Rc; } else E-=c.lam*c.lam/(2*mu); } }
    return E; };
  D prev=1e9;
  for(int o=0;o<outer;o++){
    lbfgs(phi,z,inner,1e-13,-1e300);
    D md=0; for(int i=0;i<2*N;i++) md=max(md,fabs(z[i]-z0[i])); 
    D viol=0; for(Con&c:C){ D h=cval(c,z.data()); viol=max(viol,max(0.0,-h)); viol=max(viol,min(c.lam/ mu,fabs(h))); c.lam=max(0.0,c.lam-mu*h); }
    vector<D> t(z.begin(),z.begin()+2*N); D fs=feasible_scale(t); if(fs<bests){ bests=fs; bestx=t; }
    if(md>0.1){ rebuild(); z0=z; }
    if(viol<2e-15) break; if(viol>0.3*prev) mu=min(mu*4,3e4); prev=viol;
  }
  x=bestx; s=bests; return bests; }

// ---------- geometry helpers
static bool inside(D px,D py,D s,D r){ for(size_t e=0;e<B.a.size();e++) if(B.nx[e]*px+B.ny[e]*py>s*B.a[e]-r) return false; if(B.Rc>0&&hypot(px,py)>s*B.Rc-r) return false; return true; }
static void randpt(D s,D r,D&px,D&py){ D x0=1e9,x1=-1e9,y0=1e9,y1=-1e9; for(size_t k=0;k<B.vx.size();k++){ x0=min(x0,B.vx[k]);x1=max(x1,B.vx[k]);y0=min(y0,B.vy[k]);y1=max(y1,B.vy[k]); }
  for(int t=0;t<10000;t++){ px=s*(x0+(x1-x0)*R.u()); py=s*(y0+(y1-y0)*R.u()); if(inside(px,py,s,r)) return; } }
static void init_random(vector<D>&x,D s){ x.resize(2*N); for(int i=0;i<N;i++) randpt(s,rho[i]*0.9,x[2*i],x[2*i+1]); }
static void init_hex(vector<D>&x,D s){ // equal circles: random hexagonal patch; keeps the N points deepest inside, fills up at random
  x.resize(2*N); D th=R.u()*M_PI/3; if(R.u()<0.6&&!B.a.empty()){ int e=R.i(B.a.size()); th=atan2(B.ny[e],B.nx[e])+M_PI/2; if(R.u()<0.25) th+=M_PI/6; }
  D a=1.0*(1+0.03*(R.u()-0.7)); D ox=R.u(),oy=R.u(); vector<array<D,3>> P; int K=(int)(4*sqrt((double)N)+10); D c=cos(th),sn=sin(th);
  D stretch=1+0.05*(R.u()-0.5);
  for(int i=-K;i<=K;i++) for(int j=-K;j<=K;j++){ D u=(i+ox+0.5*(j+oy))*a*stretch,v=(j+oy)*a*0.8660254037844386/stretch; D px=c*u-sn*v,py=sn*u+c*v; D dep=1e9; for(size_t e=0;e<B.a.size();e++) dep=min(dep,s*B.a[e]-0.5-B.nx[e]*px-B.ny[e]*py); if(B.Rc>0) dep=min(dep,s*B.Rc-0.5-hypot(px,py)); if(dep>-0.6) P.push_back({-dep+0.25*R.u(),px,py}); }
  sort(P.begin(),P.end()); for(int i=0;i<N;i++){ if(i<(int)P.size()){ x[2*i]=P[i][1]+0.02*R.g(); x[2*i+1]=P[i][2]+0.02*R.g(); } else randpt(s,0.4,x[2*i],x[2*i+1]); } }

static void disk_energy(const vector<D>&x,D s,vector<D>&e){ e.assign(N,0); for(int i=0;i<N;i++) for(int j=i+1;j<N;j++){ D dx=x[2*i]-x[2*j],dy=x[2*i+1]-x[2*j+1],l=rho[i]+rho[j],d2=dx*dx+dy*dy; if(d2<l*l){ D o=l-sqrt(d2); e[i]+=o*o; e[j]+=o*o; } }
  for(int i=0;i<N;i++){ for(size_t k=0;k<B.a.size();k++){ D o=B.nx[k]*x[2*i]+B.ny[k]*x[2*i+1]-s*B.a[k]+rho[i]; if(o>0) e[i]+=o*o; } if(B.Rc>0){ D o=hypot(x[2*i],x[2*i+1])-s*B.Rc+rho[i]; if(o>0) e[i]+=o*o; } } }
static void hole(const vector<D>&x,D s,int skip,D r,D&bx,D&by,int M){ // random point with the largest clearance
  D best=-1e9; for(int t=0;t<M;t++){ D px,py; randpt(s,r*0.7,px,py); D c=1e9; for(size_t e=0;e<B.a.size();e++) c=min(c,s*B.a[e]-B.nx[e]*px-B.ny[e]*py); if(B.Rc>0) c=min(c,s*B.Rc-hypot(px,py)); for(int j=0;j<N&&c>best;j++) if(j!=skip){ D dx=px-x[2*j],dy=py-x[2*j+1]; D d=sqrt(dx*dx+dy*dy)-rho[j]; if(d<c) c=d; } if(c>best){ best=c; bx=px; by=py; } } }

static void perturb(vector<D>&x,D s,int&kind){ D u=R.u();
  if(!equal_&&u<0.45){ kind=5; // swap two circles of similar size rank
    int k=1+R.i(2); for(int q=0;q<k;q++){ int i=R.i(N),w=1+R.i(max(2,N/4)); int j=min(N-1,max(0,i+(R.u()<0.5?-w:w))); swap(x[2*i],x[2*j]); swap(x[2*i+1],x[2*j+1]); } return; }
  if(u<0.62){ kind=0; // move stressed or random circles into holes
    vector<D> e; disk_energy(x,s,e); vector<int> id(N); for(int i=0;i<N;i++) id[i]=i; sort(id.begin(),id.end(),[&](int a,int b){return e[a]>e[b];});
    int k=R.u()<0.7?1:1+R.i(3); for(int q=0;q<k;q++){ int i=R.u()<0.6?id[R.i(min(N,12))]:R.i(N); D bx=0,by=0; hole(x,s,i,rho[i],bx,by,R.u()<0.5?200:15); x[2*i]=bx; x[2*i+1]=by; } }
  else if(u<0.80){ kind=1; // local shake
    D cx,cy; randpt(s,0,cx,cy); D rr=2*rmax_*(1+2.0*R.u()),am=2*rmax_*(0.2+0.6*R.u()); for(int i=0;i<N;i++) if(hypot(x[2*i]-cx,x[2*i+1]-cy)<rr){ x[2*i]+=am*(2*R.u()-1); x[2*i+1]+=am*(2*R.u()-1); } }
  else if(u<0.90){ kind=2; D am=2*rmax_*(0.05+0.35*R.u()); for(int i=0;i<2*N;i++) x[i]+=am*(2*R.u()-1); }
  else { kind=3; // rotate a cluster
    D cx,cy; randpt(s,0,cx,cy); D rr=2*rmax_*(1.2+2.5*R.u()),th=(R.u()<0.5?-1:1)*(0.15+0.9*R.u()),c=cos(th),sn=sin(th); for(int i=0;i<N;i++){ D dx=x[2*i]-cx,dy=x[2*i+1]-cy; if(dx*dx+dy*dy<rr*rr){ x[2*i]=cx+c*dx-sn*dy; x[2*i+1]=cy+sn*dx+c*dy; } } }
}

int main(int argc,char**argv){
  if(argc<2){ fprintf(stderr,"need job file\n"); return 1; }
  ifstream f(argv[1]); string line; string out; D tlim=20; D rref=0; uint64_t seed=1; int stall=400; D stop_gain=1e9; string start; D over=1e-5; int quiet=0;
  N=0; vector<D> rad;
  while(getline(f,line)){ istringstream is(line); string k; is>>k; if(k=="N") is>>N; else if(k=="plane"){ D a,b,c; is>>a>>b>>c; B.nx.push_back(a);B.ny.push_back(b);B.a.push_back(c);} else if(k=="arc") is>>B.Rc; else if(k=="vert"){ D a,b; is>>a>>b; B.vx.push_back(a);B.vy.push_back(b);} else if(k=="out") is>>out; else if(k=="time") is>>tlim; else if(k=="rref") is>>rref; else if(k=="seed") is>>seed; else if(k=="stall") is>>stall; else if(k=="over") is>>over; else if(k=="start") is>>start; else if(k=="radii"){ D a; while(is>>a) rad.push_back(a);} else if(k=="stop") is>>stop_gain; else if(k=="quiet") is>>quiet; }
  if(rad.empty()){ rho.assign(N,0.5); rmax_=0.5; } else { rho=rad; rmax_=*max_element(rad.begin(),rad.end()); equal_=false; for(D&v:rho) v*=0.5/rmax_; rmax_=0.5; }
  R.seed(seed*1000003ULL+N); D t0=now(); skin=0.35;
  // reference scale: r_unit = 0.5/s for the largest circle
  D sref=0.5/rref; D best_r=0; vector<D> bestx; long hops=0,starts=0,pol=0; int hits=0; D tbest=0;
  D st=sref/(1+over); // target container slightly smaller than the reference
  auto save=[&](){ ofstream o(out); o.precision(17); o<<best_r<<"\n"; for(int i=0;i<N;i++) o<<bestx[2*i]*best_r*2<<" "<<bestx[2*i+1]*best_r*2<<" "<<rho[i]*2*best_r<<"\n"; };
  vector<D> given; if(!start.empty()){ ifstream g(start); D a; g>>a; D rr=a; D b,c; while(g>>a>>b>>c){ given.push_back(a/(2*rr)); given.push_back(b/(2*rr)); } if((int)given.size()!=2*N) given.clear(); }
  bool done=false,usebest=false;
  while(!done&&now()-t0<tlim){ starts++; vector<D> x; 
    if(usebest){ x=bestx; usebest=false; } else if(!given.empty()&&starts%3==1) x=given; else if(equal_&&R.u()<0.5) init_hex(x,st); else init_random(x,st);
    relax(x,st*1.05,200,1e-5); D E=relax(x,st); D Eb=E; vector<D> xb=x; int no=0; D T=0.02;
    D runbest=0;
    while(no<stall&&Eb>1e-20){ if(now()-t0>tlim){ done=true; break; }
      vector<D> y=x; int kind; perturb(y,st,kind); D Ey=relax(y,st); hops++;
      if(Ey<E*(1+T)+1e-14){ x=y; E=Ey; } 
      if(Ey<Eb*(1-1e-7)-1e-22){ Eb=Ey; xb=y; no=0; } else no++;
      if(no>0&&no%100==0&&E>Eb){ x=xb; E=Eb; }
    }
    { vector<D> y=xb; D s=st; polish(y,s); pol++; D r=0.5/s; runbest=r; if(r>best_r*(1+1e-11)){ if(r>best_r*(1+3e-8)){ hits=1; tbest=now()-t0; if(r>rref*(1+3e-8)){ usebest=true; } } else hits++; best_r=r; bestx=y; save(); if(r>rref){ st=s/(1+over); } } else if(r>best_r*(1-3e-8)) hits++; }
    if(!quiet) printf("  start %ld E=%.3e r=%.12f rel=%.3e hops %ld t %.1f\n",starts,Eb,runbest,runbest/rref-1,hops,now()-t0);
    if(best_r/rref-1>stop_gain) break;
  }
  printf("RESULT N %d best %.15f ref %.15f gain %.4e hits %d starts %ld hops %ld tbest %.1f time %.1f evals %ld\n",N,best_r,rref,best_r/rref-1,hits,starts,hops,tbest,now()-t0,neval);
  return 0; }
