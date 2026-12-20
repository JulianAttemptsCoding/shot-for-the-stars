/* Optional independent exhaustive check of every supported calculator input. */
'use strict';
const {compute}=require('./engine.js');
const fs=require('node:fs'),crypto=require('node:crypto');
const max=Number(process.argv[2]||4);
if(!(Number.isInteger(max)&&max>=1&&max<=7))throw Error('Provide a width from 1 to 7');
let checks=0;
for(let n=1;n<=max;n++){
 let h=crypto.createHash('sha256'),data=Buffer.alloc(n+1),steps=0;
 for(let a=0;a<2**n;a++)for(let b=0;b<2**n;b++){
  const z=compute(a,b,n,false);
  if(z.answer!==a+b||z.final!==497+(n-1)*471)throw Error([n,a,b,z.answer]);
  for(let i=0;i<n;i++){
   let mask=2**(i+1)-1,lo=(a&mask)+(b&mask);
   if(z.stages[i][0]!==((lo>>i)&1)||z.stages[i][1]!==lo>>(i+1))throw Error([n,a,b,i]);
   data[i]=z.stages[i][0]*2+z.stages[i][1];
  }
  data[n]=z.answer;h.update(data);checks++;steps+=z.final;
 }
 console.log(n,4**n,steps,h.digest('hex'))
}
console.log('PASS',checks,'input pairs. Independent engine SHA256',crypto.createHash('sha256').update(fs.readFileSync(require.resolve('./engine.js'))).digest('hex'));
