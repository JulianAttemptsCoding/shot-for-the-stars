/* Sparse two-by-two blocks. Use with batch_readout.py and Node 18+.
   No project imports. The entire MAP rule and starting grid come from stdin.
   Alternating the partition by one cell in both axes makes each output
   tile the inner two-by-two block of four marked input tiles. */
'use strict';
const fs=require('node:fs');
const config=JSON.parse(fs.readFileSync(0,'utf8'));
const rule=config.rule;
if(!/^[01]{512}$/.test(rule)||rule[0]!=='0')throw Error('rule');
const kernel=new Uint8Array(65536);
for(let m=0;m<65536;m++){
  let out=0;
  for(const origin of [0,1,4,5]){
    let mask=0;
    for(const delta of [0,1,2,4,5,6,8,9,10])
      mask=2*mask+((m>>>(origin+delta))&1);
    out|=Number(rule[mask])<<origin;
  }
  kernel[m]=out;
}
const W=4096,O=4096,limit=262144;
const blocks=new Uint16Array(W*W);
const keys=new Int32Array(limit),vals=new Uint8Array(limit);
const pending=new Int32Array(4*limit);
function run(c){
  let n=0;
  for(const [x,y] of c.start){
    if(!Number.isInteger(x)||!Number.isInteger(y)||Math.abs(x)>=O-4||Math.abs(y)>=O-4)
      throw Error('input bounds');
    const k=((x+O)>>1)+W*((y+O)>>1);
    if(!blocks[k])keys[n++]=k;
    if(n>=limit)throw Error('initial capacity');
    blocks[k]|=1<<((x&1)+4*(y&1));
  }
  for(let j=0;j<n;j++){vals[j]=blocks[keys[j]];blocks[keys[j]]=0;}
  for(let tick=0;tick<c.ticks;tick++){
    const offset=(tick&1)?0:-W-1;
    let used=0;
    for(let j=0;j<n;j++){
      const p=keys[j],v=vals[j],col=p&(W-1);
      if(col<=0||col>=W-1||p<W||p>=W*(W-1))throw Error('evolution bounds');
      const k=p+offset;
      if(!blocks[k])pending[used++]=k;
      blocks[k]|=v<<10;
      if(!blocks[k+1])pending[used++]=k+1;
      blocks[k+1]|=v<<8;
      if(!blocks[k+W])pending[used++]=k+W;
      blocks[k+W]|=v<<2;
      if(!blocks[k+W+1])pending[used++]=k+W+1;
      blocks[k+W+1]|=v;
    }
    n=0;
    for(let j=0;j<used;j++){
      const p=pending[j],v=kernel[blocks[p]];
      blocks[p]=0;
      if(v){
        if(n>=limit)throw Error('evolution capacity');
        keys[n]=p;vals[n++]=v;
      }
    }
    if(n===0)break;
  }
  const result=[],shift=(c.ticks&1)-O;
  for(let j=0;j<n;j++){
    const p=keys[j],x=2*(p&(W-1))+shift,y=2*(p>>>12)+shift;
    for(const b of [0,1,4,5])
      if((vals[j]>>>b)&1)result.push([x+(b&1),y+(b>>>2)]);
  }
  return result;
}
for(const test of config.cases)process.stdout.write(JSON.stringify(run(test))+'\n');
