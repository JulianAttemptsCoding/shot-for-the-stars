// Lazy-rule random search for spaceships in 2-state range-2 outer-totalistic rules (5x5 box, 24 neighbours, "HROT R2").
// A birth count B_n or survival count S_n is decided only when that count first occurs, so one path stands for all rules that agree with it.
// usage: r2search KNOWN SECONDS SEED OUT [maxgen=150] [maxpop=60] [mincells=3] [maxcells=14] [maxbox=7] [budget=3000]
// KNOWN: lines "dx dy p pop" (dx>=dy>=0). Prints every speed that is missing from KNOWN or has a smaller minimum population.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <vector>
#include <string>
#include <map>
#include <tuple>
#include <chrono>
#include <algorithm>
using namespace std; typedef uint64_t u64; typedef uint32_t u32;
static const int H=64,P=6,N=H+2*P;
struct St{ u64 r[N]; int y0,y1,ox,oy; };              // rows y0..y1 are occupied (index includes padding)
static u64 rs[2]; static inline u64 rnd(){u64 a=rs[0],b=rs[1];rs[0]=b;a^=a<<23;rs[1]=a^b^(a>>17)^(b>>26);return rs[1]+b;}
static inline double uni(){return (rnd()>>11)*(1.0/9007199254740992.0);}
static inline int pop(const St&s){int c=0;for(int y=s.y0;y<=s.y1;y++)c+=__builtin_popcountll(s.r[y]);return c;}
struct Pl{ u64 t[5][N]; int a,b; };
static void planes(const St&s,Pl&p){                   // 25-cell totals (centre included) as 5 bit planes for rows y0-2..y1+2
  alignas(32) static u64 h0[N+8],h1[N+8],h2[N+8],q0[N+8],q1[N+8],q2[N+8],q3[N+8];
  int A=s.y0-4,B=s.y1+4;
  for(int y=A;y<=B+1;y++){u64 c=(y>=0&&y<N)?s.r[y]:0,a=c<<2,b=c<<1,d=c>>1,e=c>>2; u64 x=a^b,x0=x^c,c0=(a&b)|(c&x); u64 z=x0^d,s0=z^e,c1=(x0&d)|(e&z); h0[y+2]=s0;h1[y+2]=c0^c1;h2[y+2]=c0&c1;}
  for(int y=A+2;y<=B+2;y++){ // q[y]=h[y]+h[y+1]
    u64 a0=h0[y],b0=h0[y+1],a1=h1[y],b1=h1[y+1],a2=h2[y],b2=h2[y+1]; u64 c=a0&b0; q0[y]=a0^b0; u64 x=a1^b1; q1[y]=x^c; c=(a1&b1)|(c&x); x=a2^b2; q2[y]=x^c; q3[y]=(a2&b2)|(c&x);}
  p.a=s.y0-2;p.b=s.y1+2;
  for(int y=p.a;y<=p.b;y++){int k=y+2; // total = q[k-2]+q[k]+h[k+2]
    u64 a0=q0[k-2],a1=q1[k-2],a2=q2[k-2],a3=q3[k-2],b0=q0[k],b1=q1[k],b2=q2[k],b3=q3[k];
    u64 c=a0&b0,s0=a0^b0,x=a1^b1,s1=x^c; c=(a1&b1)|(c&x); x=a2^b2; u64 s2=x^c; c=(a2&b2)|(c&x); x=a3^b3; u64 s3=x^c,s4=(a3&b3)|(c&x);
    u64 e0=h0[k+2],e1=h1[k+2],e2=h2[k+2]; c=s0&e0; p.t[0][y]=s0^e0; x=s1^e1; p.t[1][y]=x^c; c=(s1&e1)|(c&x); x=s2^e2; p.t[2][y]=x^c; c=(s2&e2)|(c&x); p.t[3][y]=s3^c; c=s3&c; p.t[4][y]=s4^c;}
}
static inline u64 mask(const Pl&p,int v,int y){u64 m=~0ull; m&=(v&1)?p.t[0][y]:~p.t[0][y]; m&=(v&2)?p.t[1][y]:~p.t[1][y]; m&=(v&4)?p.t[2][y]:~p.t[2][y]; m&=(v&8)?p.t[3][y]:~p.t[3][y]; m&=(v&16)?p.t[4][y]:~p.t[4][y]; return m;}
static void present(const St&s,const Pl&p,u32&PB,u32&PS){ // PB bit n: dead cell with n neighbours; PS bit n: live cell with n neighbours
  PB=PS=0; u64 o3=0,o4=0; for(int y=p.a;y<=p.b;y++){o3|=p.t[3][y];o4|=p.t[4][y];} int mx=o4?25:o3?15:7;
  for(int v=1;v<=mx;v++){u64 d=0,l=0; for(int y=p.a;y<=p.b;y++){u64 m=mask(p,v,y);d|=m&~s.r[y];l|=m&s.r[y];} if(d)PB|=1u<<v; if(l)PS|=1u<<(v-1);} }
static void advance(St&s,const Pl&p,u32 PB,u32 PS,u32 B,u32 S){
  static u64 n[N]; for(int y=p.a;y<=p.b;y++)n[y]=0;
  for(u32 m=PB&B;m;m&=m-1){int v=__builtin_ctz(m);for(int y=p.a;y<=p.b;y++)n[y]|=mask(p,v,y)&~s.r[y];}
  for(u32 m=PS&S;m;m&=m-1){int v=__builtin_ctz(m)+1;for(int y=p.a;y<=p.b;y++)n[y]|=mask(p,v,y)&s.r[y];}
  for(int y=s.y0;y<=s.y1;y++)s.r[y]=0; int a=p.a,b=p.b; while(a<=b&&!n[a])a++; while(b>=a&&!n[b])b--; for(int y=a;y<=b;y++)s.r[y]=n[y]; s.y0=a;s.y1=b;}
static bool recentre(St&s){ // keep a margin of 6 cells; false if too large
  u64 o=0;for(int y=s.y0;y<=s.y1;y++)o|=s.r[y]; int x0=__builtin_ctzll(o),x1=63-__builtin_clzll(o); int w=x1-x0+1,h=s.y1-s.y0+1; if(w>44||h>44)return false;
  if(x0<6||x1>57){int t=(64-w)/2-x0; if(t>0)for(int y=s.y0;y<=s.y1;y++)s.r[y]<<=t; else for(int y=s.y0;y<=s.y1;y++)s.r[y]>>=-t; s.ox-=t;}
  if(s.y0<P+4||s.y1>=P+H-4){int t=(N-h)/2-s.y0; u64 q[N];memset(q,0,sizeof q);for(int y=s.y0;y<=s.y1;y++)q[y+t]=s.r[y];memcpy(s.r,q,sizeof q);s.y0+=t;s.y1+=t;s.oy-=t;} return true;}
static inline u64 hashp(const St&s,int&x,int&y){u64 o=0;for(int i=s.y0;i<=s.y1;i++)o|=s.r[i];int a=__builtin_ctzll(o);x=s.ox+a;y=s.oy+s.y0;u64 h=0x9E3779B97F4A7C15ull*(s.y1-s.y0+1);
  for(int i=s.y0;i<=s.y1;i++){h^=(s.r[i]>>a);h*=0xD6E8FEB86659FD93ull;h^=h>>32;}return h;}
static string rle(const St&s){u64 o=0;for(int y=s.y0;y<=s.y1;y++)o|=s.r[y];int a=__builtin_ctzll(o);string q;int nl=0;
  for(int y=s.y0;y<=s.y1;y++){u64 r=s.r[y]>>a; if(r){if(nl){if(nl>1)q+=to_string(nl);q+='$';nl=0;} int x=0; while(r){int z=__builtin_ctzll(r); if(z){if(z>1)q+=to_string(z);q+='b';r>>=z;} int c=(~r)?__builtin_ctzll(~r):64; if(c>1)q+=to_string(c);q+='o'; if(c>=64)r=0; else r>>=c;}} nl++;}
  return q+"!";}
static map<tuple<int,int,int>,int> known; static FILE*fo; static u64 nship=0,nnew=0;
static void report(St s,u32 B,u32 S,u32 Bk,u32 Sk,int p,int dx,int dy){ // s is on the cycle: find the phase of least population, then least box area
  nship++; int ax=abs(dx),ay=abs(dy); if(ax<ay)swap(ax,ay); auto key=make_tuple(ax,ay,p); auto it=known.find(key);
  int best=1<<30,ba=0; St bs=s; Pl pl; u32 UB=0,US=0;
  for(int i=0;i<p;i++){int c=pop(s);u64 o=0;for(int y=s.y0;y<=s.y1;y++)o|=s.r[y];int w=64-__builtin_clzll(o)-__builtin_ctzll(o),ar=w*(s.y1-s.y0+1); if(c<best||(c==best&&ar<ba)){best=c;ba=ar;bs=s;} u32 PB,PS;planes(s,pl);present(s,pl,PB,PS);UB|=PB;US|=PS;advance(s,pl,PB,PS,B,S);recentre(s);}
  if(it!=known.end()&&it->second<=best)return; int old=it==known.end()?0:it->second; known[key]=best; nnew++;
  // free counts in the reported rule are switched off; UB,US list the counts that occur during one period
  fprintf(fo,"%d\t%d\t%d\t%d\t%d\t%08x\t%08x\t%08x\t%08x\t%s\t%d\t%d\n",ax,ay,p,best,old,B&UB,UB,S&US,US,rle(bs).c_str(),dx,dy); fflush(fo);}
struct Dec{St s;int g;u32 B,Bk,S,Sk,uB,uS;int i,n;};
int main(int c,char**v){
  if(c<5)return 1; {FILE*f=fopen(v[1],"r");int a,b,p,q;while(f&&fscanf(f,"%d %d %d %d",&a,&b,&p,&q)==4)known[make_tuple(a,b,p)]=q;if(f)fclose(f);} 
  double sec=atof(v[2]);u64 sd=strtoull(v[3],0,10);rs[0]=sd*0x9E3779B97F4A7C15ull+1;rs[1]=sd^0xD1B54A32D192ED03ull;for(int i=0;i<20;i++)rnd(); fo=fopen(v[4],"a");
  int maxgen=c>5?atoi(v[5]):150,maxpop=c>6?atoi(v[6]):60,mc=c>7?atoi(v[7]):3,Mc=c>8?atoi(v[8]):14,mb=c>9?atoi(v[9]):7,budget=c>10?atoi(v[10]):3000;
  auto t0=chrono::steady_clock::now(); vector<u64>hs(maxgen+2);vector<int>px(maxgen+2),py(maxgen+2); u64 gens=0,seeds=0,leaves=0; Pl pl;
  while(true){ if((seeds&255)==0&&chrono::duration<double>(chrono::steady_clock::now()-t0).count()>sec)break; seeds++;
    St s;memset(&s,0,sizeof s);int w=2+rnd()%(mb-1),h=2+rnd()%(mb-1),n=mc+rnd()%(Mc-mc+1); if(n>w*h*3/4)continue; int y0=N/2-h/2; int k=0; while(k<n){int x=30+rnd()%w,y=y0+rnd()%h; if(!(s.r[y]>>x&1)){s.r[y]|=1ull<<x;k++;}}
    s.y0=y0;s.y1=y0+h-1;while(!s.r[s.y0])s.y0++;while(!s.r[s.y1])s.y1--; double pB=0.08+0.45*uni(),pS=0.05+0.7*uni();
    u32 B=0,Bk=(rnd()%20)?6u:2u,S=0,Sk=0; if((rnd()%4)==0)Bk|=8; // B1 never; B2 rarely, B3 less often
    vector<Dec>st;int g=0;long used=0; int wid=1+rnd()%4;
    while(true){ bool leaf=false; int x,y; u64 hh=hashp(s,x,y); 
      for(int i=g-1;i>=0;i--)if(hs[i]==hh){int dx=x-px[i],dy=y-py[i]; if(dx||dy)report(s,B,S,Bk,Sk,g-i,dx,dy); leaf=true;break;}
      hs[g]=hh;px[g]=x;py[g]=y; if(g>=maxgen)leaf=true; u32 PB=0,PS=0;
      if(!leaf){planes(s,pl);present(s,pl,PB,PS);u32 uB=PB&~Bk,uS=PS&~Sk; if(uB|uS){Dec d;d.s=s;d.g=g;d.Bk=Bk|uB;d.Sk=Sk|uS;d.uB=uB;d.uS=uS; for(u32 m=uB;m;m&=m-1)if(uni()<pB)B|=m&-m; for(u32 m=uS;m;m&=m-1)if(uni()<pS)S|=m&-m; d.B=B;d.S=S;d.i=0;int q=__builtin_popcount(uB)+__builtin_popcount(uS);d.n=min(wid,1<<min(q,6));if(d.n>1)st.push_back(d);Bk|=uB;Sk|=uS;}
        advance(s,pl,PB,PS,B,S);g++;gens++;used++; if(s.y0>s.y1)leaf=true; else if(!recentre(s)||pop(s)>maxpop)leaf=true;}
      if(leaf){leaves++; if(used>budget)break; bool ok=false; while(!st.empty()){Dec&d=st.back();d.i++; if(d.i>=d.n){st.pop_back();continue;} // try another random assignment of the counts first seen at this node
            B=d.B&~d.uB;S=d.S&~d.uS; for(u32 m=d.uB;m;m&=m-1)if(uni()<pB)B|=m&-m; for(u32 m=d.uS;m;m&=m-1)if(uni()<pS)S|=m&-m; Bk=d.Bk;Sk=d.Sk;s=d.s;g=d.g; 
            planes(s,pl);present(s,pl,PB,PS);advance(s,pl,PB,PS,B,S);g++;gens++;used++; if(s.y0>s.y1||!recentre(s)||pop(s)>maxpop)continue; ok=true;break;} if(!ok)break;}
    }
  }
  double T=chrono::duration<double>(chrono::steady_clock::now()-t0).count(); fprintf(stderr,"seeds %llu gens %llu (%.2f M/s) leaves %llu ships %llu new/smaller %llu speeds now %zu\n",(unsigned long long)seeds,(unsigned long long)gens,gens/T/1e6,(unsigned long long)leaves,(unsigned long long)nship,(unsigned long long)nnew,known.size());
}
