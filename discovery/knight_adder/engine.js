/* Independent integer implementation for the calculator. x,y increase right,down. */
'use strict';
const KEY='MAPBCleWGEkSjNgEeiBhDCAJEijSDKxzDLJFECBsDBAJJAohOiAAyKBJJIIgAJAoBBIBiKBJAgIooIA4BJAqAAIoA';
const stride=32768;
function pt(x,y){return x+y*stride}
function xy(p){const y=Math.round(p/stride);return [p-stride*y,y]}
const bits=atob(KEY.substring(3)+'==');
const map=Array.from({length:512},(_,i)=>bits.charCodeAt(i>>3)>>(7-i%8)&1);
const delta=[-stride-1,-stride,1-stride,-1,0,1,stride-1,stride,stride+1];
function step(s){
 const codes=new Map();
 for(const p of s){
  for(let i=0;i<9;i++){
   let q=p+delta[i];codes.set(q,(codes.get(q)||0)|(1<<i))
  }
 }
 let out=[];codes.forEach((v,p)=>{if(map[v])out.push(p)});return out
}
const j=[[pt(0,0),pt(1,0),pt(2,0),pt(3,0),pt(2,1),pt(2,2),pt(0,3),pt(2,3),pt(1,4)]];
for(let k=0;k<7;k++)j.push(step(j[k]));
function J(t){let q=Math.floor(t/8);return j[t-8*q].map(p=>p+pt(2*q,q))}
function add(s,x,y){return s.map(p=>p+pt(x,y))}
function flip(s,fn){return s.map(p=>fn(...xy(p)))}
function A(t){return J(t)}
function B(t){return flip(J(t),(x,y)=>pt(x,10-y))}
function D(t){return flip(J(t+1),(x,y)=>pt(y+15,x-24))}
function E(t){return add(J(t+1),-12,-4)}
function F(t){return flip(J(t+2),(x,y)=>pt(193-y,x-93))}
function G(t){return flip(J(t+2),(x,y)=>pt(12+x,87-y))}
function SUM(t){return add(E(t-183),34,19)}
function site(s,i){return add(s,i*142,-24*i)}
function assemble(a,b,n){
 let cells=[];
 for(let i=0;i<n;i++){
  const t=-29-471*i;
  let clocks=[...D(t),...E(t),...add(D(t-183),34,19),...SUM(t),...F(t),...G(t)];
  if((a>>i)&1)clocks.push(...A(t));if((b>>i)&1)clocks.push(...B(t));
  cells.push(...site(clocks,i))
 }
 if(new Set(cells).size!==cells.length)throw Error('Inputs overlap');
 return cells
}
function lane(i,n,t){let k=Math.min(i,n-1);return site((i===n?G:SUM)(t-29-k*471),k)}
function decode(state,n,t){
 const left=new Set(state),out=[];
 for(let i=0;i<=n;i++){
  const predicted=lane(i,n,t),hit=predicted.every(p=>left.has(p));
  if(hit)for(let p of predicted)left.delete(p);
  out.push(Number(hit))
 }
 if(left.size)throw Error('Unaccounted output cells');
 return out
}
function compute(a,b,n,save=true){
 if(![a,b,n].every(Number.isInteger)||n<1||n>7||Math.min(a,b)<0||Math.max(a,b)>=2**n)throw Error('Invalid operands');
 let final=497+471*(n-1),s=assemble(a,b,n),frames=save?[s]:null,stages=[];
 for(let t=1;t<=final;t++){
  s=step(s);if(save)frames.push(s);
  if((t-497)%471===0&&t>=497){
   let i=(t-497)/471;
   let has=fn=>Number(site(fn(468),i).every(p=>s.includes(p)));
   stages.push([has(SUM),has(G)])
  }
 }
 let output=decode(s,n,final),answer=output.reduce((v,d,i)=>v+d*2**i,0);
 if(stages.some((z,i)=>z[0]!==output[i])||stages.at(-1)[1]!==output[n])throw Error('Inconsistent phases');
 return {a,b,n,frames,stages,final,output,answer}
}
function rle(s,tag){
 let points=s.map(xy),x=points.map(p=>p[0]),y=points.map(p=>p[1]),l=Math.min(...x),u=Math.min(...y);
 let w=Math.max(...x)-l+1,h=Math.max(...y)-u+1,live=new Set(s),body='';
 for(let row=0;row<h;row++){
  let v='';for(let col=0;col<w;col++)v+=live.has(pt(l+col,u+row))?'o':'b';
  body+=v.replace(/b+$/,'')+(row===h-1?'!':'$')
 }
 let data=body.replace(/(.)\1+/g,v=>String(v.length)+v[0]);
 return '#N '+tag+'\nx = '+w+', y = '+h+', rule = '+KEY+'\n'+data.match(/.{1,70}/g).join('\n')+'\n'
}
if(typeof module!=='undefined')module.exports={compute,assemble,rle,KEY,step,xy,J};
