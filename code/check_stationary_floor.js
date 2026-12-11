// Stationary regret floor 0.00298 on the whole four-player box (Node.js, no modules).
// Integer (BigInt) interval arithmetic: probabilities are multiples of 2^-36, every
// product and interpolation is rounded outward (floor for lower ends, ceiling for
// upper ends); no floating point is used in any decision. The hazard cube [0,1]^4 is
// bisected; a box is closed when player A's hazard is not the largest (symmetry),
// when its total hazard is at most 10^-4 (treated in the paper), or when the Quit or
// Never gain of some player exceeds 0.00298 everywhere in the box. Run: node check_stationary_floor.js
const S=1n<<36n, EQ=100000n, E=298n;
const m=(a,b)=>a<b?a:b, M=(a,b)=>a>b?a:b;
function fl(a,b){return a>=0n?a/b:-((-a+b-1n)/b)}
function ce(a,b){return -fl(-a,b)}
function milli(a) {
 const raw=String(a), neg=raw[0]==="-";
 const [whole,fraction=""]=(neg?raw.slice(1):raw).split(".");
 if (!/^\d+$/.test(whole)||!/^\d{0,3}$/.test(fraction)) throw Error("non-exact mill input");
 const z=1000n*BigInt(whole)+BigInt(fraction.padEnd(3,"0"));
 return neg?-z:z;
}
function I(a,b=a){return[fl(S*milli(a),1000n),ce(S*milli(b),1000n)]}
function H(box){let a=S,b=S;for(let [l,u] of box){a=fl(a*(S-u),S);b=ce(b*(S-l),S)}return[S-b,S-a]}
const team=[1,0,3,2], eager=[2,3,1,0];
const R=Array.from({length:16},(_,m)=>Array.from({length:4},(_,i)=>{
 let arr=[0,1,2,3].filter(j=>m>>j&1),ct=arr.length,own=arr.includes(i);
 if (!ct)return I(0);
 if(ct===1){let j=arr[0];return own?I(0):j===team[i]?I(2.99,3.01):I(-1.01,-.99)}
 if(ct===2){
   let [j,k]=arr, designated=team[j]===k;
   if(!own) return designated?I(-10.2,-9.8):I(0,1);
   if(designated||eager[j]===k&&i===k||eager[k]===j&&i===j)return I(.001,.01);
   return I(-101,-99)
 }
 return own?I(-2010,-1990):I(0,1)
}));
const stats=Array.from({length:4},(_,i)=>Array.from({length:8},(_,m)=>{
 let j=0,s=0;for(let k=0;k<4;k++)if(k!==i){if(m>>j&1)s|=1<<k;j++}
 return [R[s][i],R[s|1<<i][i]]
}));

function ex(box,r){
 for(let [l,u] of box){
  let v=[];
  for(let j=0;j<r.length;j+=2){
   let [a,b]=r[j], [c,d]=r[j+1];
   v.push([a+fl((c-a)*(c>=a?l:u),S),b+ce((d-b)*(d>=b?u:l),S)])
  }
  r=v
 }
 return r[0]
}
function D(box,i){
 let h=H(box),stat=stats[i];
 let b=ex(box,stat.map(x=>x[0])),q=ex(box,stat.map(x=>x[1]));
 let v=[q[0]*h[0],q[0]*h[1],q[1]*h[0],q[1]*h[1]];
 return [b[0]-ce(v.reduce(M),S),b[1]-fl(v.reduce(m),S),h[1]]
}
let upper=S;
let sta=[[Array.from({length:4},()=>[0n,upper]),0]],nodes=0,depth=0,small=0,reject=0;
while(sta.length){
 const [box,dep]=sta.pop();nodes++;depth=Math.max(depth,dep);
 if(nodes%1000000===0)console.log({nodes,depth,small,reject});
 if(box.slice(1).some(p=>p[0]>box[0][1])){reject++;continue}
 if(10000n*box.reduce((s,p)=>s+p[1],0n)<=S){small++;continue}
 let Hall=H(box)[1],rej=false;
 for(let i=0;i<4;i++){
   let p=box[i],d=D(box.filter((_,j)=>j!==i),i);
   if((d[0]>0&&EQ*p[0]*d[0] > E*d[2]*Hall)||(d[1]<0&&EQ*(S-p[1])*(-d[1])>E*S*Hall)){rej=true;break}
 }
 if(rej){reject++;continue}
 let k=0;for(let j=1;j<4;j++)if(box[j][1]-box[j][0]>box[k][1]-box[k][0])k=j;
 const [a,b]=box[k],m=(a+b)/2n;
 if(m===a||m===b){console.log({box,dep,nodes,depth,small,reject});throw Error("stuck")}
 const lhs=box.slice(),rhs=box.slice();lhs[k]=[a,m];rhs[k]=[m,b];
 sta.push([rhs,dep+1],[lhs,dep+1])
}
console.log({nodes,depth,small,reject});
if(nodes!==2302737||depth!==82||small!==24||reject!==1151345) throw Error('branch counts differ from 2302737, 82, 24, 1151345');
