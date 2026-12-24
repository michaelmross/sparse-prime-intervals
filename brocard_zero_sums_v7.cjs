#!/usr/bin/env node
// Numerical certificates for "Sparse prime intervals and sums over zeta zeros".
// Run: node brocard_zero_sums_v7.cjs [brocard_zero_check.csv]
// No dependencies. Checks the explicit constants in Sections 4 and 6 and Supplements S1–S3.
// It does not check the analytic argument or prove Brocard's conjecture.
"use strict";
const assert = require("node:assert/strict");

// Convolve G(x) = (1-x^2)(20-7x^2+x^4) on [-1,1] with itself.
// For t in [0,2] integrate G(x)G(t-x) from t-1 to 1, symbolically.
// Store 13! times the convolution so the integrated coefficients are integers.
function binom(n,k) {
  let b=1n;
  for(let j=1;j<=k;j++) b=b*BigInt(n-j+1)/BigInt(j);
  return b;
}
function sign(j) { return j%2 ? -1n : 1n; }
function gcd(x,y) { return y ? gcd(y,x%y) : (x<0n?-x:x); }
const fact=6227020800n;
const G=[20n,0n,-27n,0n,8n,0n,-1n], C=Array(14).fill(0n);
for(let i=0;i<G.length;i++) for(let j=0;j<G.length;j++) {
  for(let k=0;k<=j;k++) {
    const d=i+k+1, e=j-k;
    assert.equal(fact%BigInt(d),0n);
    const b=G[i]*G[j]*binom(j,k)*sign(k)*(fact/BigInt(d));
    C[e]+=b;
    for(let l=0;l<=d;l++) C[e+l]-=b*binom(d,l)*sign(d-l);
  }
}
assert.equal(C[1],0n);
assert.equal(C.reduce((v,x,i)=>v+x*(2n**BigInt(i)),0n),0n);
assert.equal(C.reduce((v,x,i)=>v+x*BigInt(i)*(2n**BigInt(i)),0n),0n);
const A=C.map((x,i)=>4n*x+BigInt((i+1)*(i+2))*(C[i+2]||0n));
// A[i] equals 4*13! times the t^i coefficient of C+C''/4.
assert.equal(A[0]*45045n,6670184n*4n*fact);
assert.equal(2n*(20n*105n-27n*35n+8n*21n-105n/7n)*35n,872n*105n);
let den=1n;
for(let k=1n;k<=27n;k++) den=den*k/gcd(den,k);
let sq=0n;
for(let i=0;i<A.length;i++) for(let j=0;j<A.length;j++) {
  const m=BigInt(i+j+1);
  sq+=A[i]*A[j]*(2n**m)*(den/m);
}
let num=A[0]*A[0]*den;
const g=gcd(num,sq);
num/=g; sq/=g;
assert.equal(num,28540508794543095n);
assert.equal(sq,73989127691173552n);

// Rational intervals with grid 10^(-50). Every operation rounds outwards.
const S=10n**50n;
function floor(a,b) { assert(b>0n); return a>=0n ? a/b : -((-a+b-1n)/b); }
function rat(a,b=1) {
  a=BigInt(a)*S; b=BigInt(b);
  return [floor(a,b),-floor(-a,b)];
}
const zero=rat(0), one=rat(1);
function add([a,b],[c,d]) {return [a+c,b+d];}
function neg([a,b]) {return [-b,-a];}
function sub(x,y) {return add(x,neg(y));}
function mul([a,b],[c,d]) {
  const v=[a*c,a*d,b*c,b*d];
  return [floor(v.reduce((x,y)=>x<y?x:y),S),-floor(-v.reduce((x,y)=>x>y?x:y),S)];
}
function div(x,[a,b]) {
  assert(a>0n||b<0n);
  if(b<0n) return div(neg(x),[-b,-a]);
  return mul(x,[floor(S*S,b),-floor(-S*S,a)]);
}
function widen(y,z) {
  const e=[z[0],z[1]].map(v=>v<0n?-v:v).reduce((a,b)=>a>b?a:b);
  return add(y,[-e,e]);
}
function atanInv(n) {
  let s=zero, t=rat(1,n);
  for(let j=0;j<32;j++) {
    s=add(s,div(t,rat(2*j+1)));
    t=div(neg(t),rat(n*n));
  }
  return widen(s,div(t,rat(65)));
}
const pi=sub(mul(rat(16),atanInv(5)),mul(rat(4),atanInv(239)));
// Absolute argument <= 8. After 40 terms the remainder is bounded by
// the next term, since the entire tail decreases and alternates.
function trig(x,k) {
  assert(x[0]>=-8n*S&&x[1]<=8n*S);
  let s=zero,t=k===0?one:x;
  for(let j=0;j<40;j++) {
    s=add(s,t);
    const n=k+2*j+1;
    t=div(neg(mul(t,mul(x,x))),rat(n*(n+1)));
  }
  return widen(s,t);
}
const sin=x=>trig(x,1), cos=x=>trig(x,0);
const r=rat(373,200), a=neg(div(mul(r,cos(r)),sin(r)));
assert(a[0]>0n && r[0]>pi[1]/2n && r[1]<pi[0]);
const weight=x=>div(pi,add(one,div(a,add(mul(a,a),mul(x,x)))));
const nodes=[zero,r,neg(r),rat(2),rat(-2)];
const w=[weight(zero),weight(r),weight(r),rat(-101,40),rat(-101,40)];
// Supplement S1. The endpoint weight is -b. Check the fixed-r minimizer
// independently of the rational b used for the certificate.
const certK=t=>div(sin(mul(rat(2),t)),mul(pi,t));
const certDen=add(div(rat(2),pi),certK(rat(4)));
assert(certDen[0]>0n);
const certNum=add(mul(w[0],certK(rat(2))),
  mul(w[1],add(certK(sub(rat(2),r)),certK(add(rat(2),r)))));
const bStar=div(certNum,certDen);
assert(bStar[0]>rat(2525659,1000000)[1] && bStar[1]<rat(2525660,1000000)[0]);
let upper=zero;
for(let i=0;i<5;i++) for(let j=0;j<5;j++) {
  const t=sub(nodes[i],nodes[j]);
  const K=i===j ? div(rat(2),pi) : div(sin(mul(rat(2),t)),mul(pi,t));
  upper=add(upper,mul(mul(w[i],w[j]),K));
}
const lower=mul(pi,rat(num,sq));
assert(lower[0]>rat(12118355,10000000)[1]);
assert(lower[1]<rat(12118356,10000000)[0]);
assert(upper[1]<rat(121771,100000)[0]);
assert(lower[0]>mul(rat(995,1000),upper)[1]);
// The prime-count implication in Section 6.5, tested after squaring.
const g0=rat(872,35), a0=rat(6670184,45045);
assert(div(mul(pi,a0),mul(g0,g0))[0]>rat(74945,100000)[1]);
const cut=sub(one,div(mul(rat(36,10000),mul(g0,g0)),mul(pi,a0)));
assert(cut[0]>0n && mul(lower,mul(cut,cut))[0]>rat(6,5)[1]);
function display([a,b]) {
  const t=S/(10n**12n);
  function fmt(i) {return String(i/(S/t))+"."+String(i%(S/t)).padStart(12,"0");}
  return "["+fmt(floor(a,t))+", "+fmt(-floor(-b,t))+"]";
}
console.log("C / pi = "+num+" / "+sq);
console.log("Kernel lower bound    "+display(lower));
console.log("Fixed-r minimizer b*  "+display(bStar));
console.log("Five-node upper bound "+display(upper));
console.log("Bandwidth at cap 4    "+display(mul(rat(3,8),pi)));


// Section 6.1. The positive lobes telescope. Integrate the sinc
// expansion at pi with outward rounding. For j >= 1 the ratio
// is <= pi^2 / (2j+3)^2 < 1, so the tail is alternating.
function sineIntegralAtPiOverPi() {
  const pi2=mul(pi,pi);
  assert(pi2[1] < 10n*S);
  let term=one, partial=zero;
  for (let j=0;j<=14;j++) {
    partial=add(partial,term);
    const ratio=rat(2*j+1,(2*j+2)*(2*j+3)**2);
    term=neg(mul(term,mul(pi2,ratio)));
  }
  assert(term[1]<0n);
  return [add(partial,term)[0], partial[1]];
}
const siRatio=sineIntegralAtPiOverPi();
const J=div(sub(one,siRatio),rat(2));
const score=sub(rat(2),mul(rat(8),J));
const cStar=div(score,rat(2));
assert(cStar[0] > rat(178979744472n,10n**12n)[1]);
assert(cStar[1] < rat(178979744473n,10n**12n)[0]);
assert(cStar[0] > rat(1789,10000)[1]);
assert(cStar[1] < rat(17898,100000)[0]);
assert(sub(score,rat(8,100))[0]>rat(2779,10000)[1]);
console.log("Positive exterior J  "+display(J));
console.log("Three-square score    "+display(score));
console.log("Maximum forced        "+display(cStar));
console.log("At V(n) <= 0.04       "+display(sub(score,rat(8,100))));

// Sections 6.1 and 6.5. The cap 16/5 is the analytic input in Appendix A.
const primeCap=rat(16,5);
const improved=sub(one,mul(primeCap,J));
const threeMin=mul(rat(2),sub(improved,rat(1,3)));
assert(improved[0]>rat(34318379,100000000)[1] && improved[1]<rat(34318380,100000000)[0]);
assert(threeMin[0]>rat(197,10000)[1]);
const alpha=sub(one,div(one,primeCap));
assert.deepEqual(alpha,rat(11,16));
console.log("Three samples, 16/5   "+display(improved));
console.log("At V(n) <= 1/3        "+display(threeMin));
console.log("Cutoff, cap 16/5      "+display(mul(rat(11,32),pi)));

// Section 6.3 and Supplements S2–S3. Check the two derivatives for the five-square optimum.
// Independent enclosure with the same directed rounding, using longer series.
(function checkFive() {
// For Si(y) use lead=y. For Si(pi*t)/pi use lead=t.
// The omitted tail after j=56 alternates and decreases for |y| <= 19.
function siSeries(lead,ySquared) {
  assert(ySquared[0]>=0n && ySquared[1]<=361n*S);
  let term=lead,total=zero;
  for(let j=0;j<=56;j++) {
    total=add(total,term);
    const i=2*j+1;
    term=mul(neg(mul(term,ySquared)),rat(i,(i+1)*(i+2)**2));
  }
  return widen(total,term);
}
const A=t=>siSeries(t,mul(mul(pi,pi),mul(t,t)));
const half=rat(1,2), three=rat(3);
const J=mul(half,sub(one,A(one)));
const I=add(sub(A(one),mul(rat(2),A(rat(2)))),A(three));
const edge=t=>add(A(sub(t,one)),A(add(t,one)));
const B=t=>sub(add(A(sub(t,three)),A(add(t,three))),edge(t));
const primitive=t=>add(A(t),mul(half,edge(t)));
const gap=t=>sub(sub(B(three),B(t)),I);
const lo=rat(278861767071n,10n**11n),hi=rat(278861767073n,10n**11n);
assert(gap(lo)[0]>0n && gap(hi)[1]<0n);
assert(sub(mul(rat(2),A(one)),A(rat(2)))[0]>0n);
console.log("Root bracket OK: 2.78861767071 < z < 2.78861767073.");
const z=[lo[0],hi[1]];
const mass=div(sub(div(rat(9),mul(z,z)),one),rat(16));
assert(mass[0]>0n && mass[1]<rat(5,64)[0]);
// primitive' = 2 K_0 < 0 on (2,3).
const uz=[primitive(hi)[0],primitive(lo)[1]];
const opt=sub(add(J,primitive(three)),uz);
assert(opt[1]<J[0]);
const ext=add(mul(half,sub(one,cos(rat(4)))),sub(pi,mul(rat(2),siSeries(rat(4),rat(16)))));
const m3=sub(one,div(mul(three,ext),pi));
const lower=mul(mul(half,pi),sub(m3,half));
const threshold=(cap,integral=opt)=>sub(one,mul(cap,integral));
function check(name,[l,h],digits) {
  const scale=10n**BigInt(digits.length);
  assert(l<=h && l*scale>BigInt(digits)*S && h*scale<(BigInt(digits)+1n)*S,name);
  console.log(name+" = 0."+digits+"...");
}
check("m_3",m3,"5683639771");
check("a_P coefficient",lower,"10738588");
check("J",J,"2052550638");
check("I",I,"219759");
check("Total mass on +/-3",mass,"0098343489");
check("J_min",opt,"2042042801");
check("Three samples at cap 3",threshold(three,J),"38423480");
check("Five samples at cap 3",threshold(three),"38738715");
check("Five samples at cap 16/5",threshold(rat(16,5)),"34654630");
check("Five samples at cap 4",threshold(rat(4)),"18318287");

const midSample=add(improved,mul(primeCap,I));
check("Excess over one at offsets +/-3, 16/5",sub(midSample,one),"04641507");
const highSample=add(threshold(three,J),mul(three,I));
check("Excess over one at offsets +/-3",sub(highSample,one),"0435141");
check("Three samples at cap 36/11",threshold(rat(36,11),J),"32825615");
check("At V <= 1/3 for all three samples",mul(rat(2),sub(threshold(three,J),rat(1,3))),"10180295");
assert.deepEqual(sub(one,div(one,three)),rat(2,3));
assert.deepEqual(div(mul(rat(4),three),sub(three,one)),rat(6));
assert.deepEqual(mul(rat(8),primeCap),rat(128,5));
assert.deepEqual(mul(primeCap,primeCap),rat(256,25));
console.log("Energy constants at cap 16/5 (growing, fixed): "+display(div(rat(128,5),pi))+" "+display(div(rat(256,25),pi)));
console.log("Cutoff at cap 3       "+display(div(pi,three)));
for(const cap of [3,4]) {
  const grow=mul(rat(8),rat(cap)), fixed=mul(rat(cap),rat(cap));
  assert.deepEqual(mul(rat(64),rat(cap,8)),grow);
  console.log("Energy constants at cap "+cap+" (growing, fixed): "+display(div(grow,pi))+" "+display(div(fixed,pi)));
}
})();

// Section 6.4. Use a separate exact-fraction implementation of pi.
(function checkFejer() {
function gcd(a, b) {
  while (b) [a, b] = [b, a % b];
  return a < 0n ? -a : a;
}
function q(n, d = 1n) {
  assert(d > 0n);
  const g = gcd(n, d);
  return {n: n/g, d: d/g};
}
function add(a,b) { return q(a.n*b.d + b.n*a.d, a.d*b.d); }
function sub(a,b) { return q(a.n*b.d - b.n*a.d, a.d*b.d); }
function mul(a,b) { return q(a.n*b.n, a.d*b.d); }
function div(a,b) { assert(b.n > 0n); return q(a.n*b.d, a.d*b.n); }
function lt(a,b) { return a.n*b.d < b.n*a.d; }
function fact(n) {
  let x = 1n;
  for (let j=2n; j<=n; ++j) x *= j;
  return x;
}
// Two adjacent partial sums bracket the value once the remaining
// unsigned terms decrease to zero. All three series have this property
// for j >= 2 by the ratios of their consecutive terms.
function bracket(term, last) {
  let x = q(0n);
  for(let j=0n; j<=last; ++j) x = (j%2n ? sub : add)(x,term(j));
  const y = (last%2n ? add : sub)(x,term(last+1n));
  return lt(x,y) ? [x,y] : [y,x];
}
function atanInv(b) {
  return bracket(j=>q(1n,(2n*j+1n)*b**(2n*j+1n)), 24n);
}
const [a0,a1] = atanInv(5n), [b0,b1] = atanInv(239n);
const pi0 = sub(mul(q(16n),a0),mul(q(4n),b1));
const pi1 = sub(mul(q(16n),a1),mul(q(4n),b0));
const [c0,c1] = bracket(j=>q(4n**(2n*j),fact(2n*j)),14n);
const [s0,s1] = bracket(j=>q(4n**(2n*j+1n),(2n*j+1n)*fact(2n*j+1n)),14n);
function integral(pi,cos,si) {
  return add(div(sub(q(1n),cos),q(2n)), sub(pi,mul(q(2n),si)));
}
const i0=integral(pi0,c1,s1), i1=integral(pi1,c0,s0);
assert(lt(q(0n),i0));
const m0=sub(q(1n),div(mul(q(4n),i1),pi0));
const m1=sub(q(1n),div(mul(q(4n),i0),pi1));
assert(lt(q(42448530n,100000000n),m0) && lt(m1,q(42448531n,100000000n)));
function threshold(m,pi) { return mul(div(pi,q(2n)),sub(m,q(2n,5n))); }
const t0=threshold(m0,pi0), t1=threshold(m1,pi1);
assert(lt(q(384n,10000n),t0));
function decimal(x,up) {
  assert(x.n >= 0n);
  const base=10n**13n;
  const k=(base*x.n+(up ? x.d-1n : 0n))/x.d;
  return String(k/base)+'.'+String(k%base).padStart(13,'0');
}
function show(name,l,h) {
  assert(lt(l,h));
  console.log(name+' in ['+decimal(l,false)+', '+decimal(h,true)+']');
}
show('m(2)',m0,m1);
function capped(m,ratio) {return sub(q(1n),mul(ratio,sub(q(1n),m)));}
for (const [cap,ratio,expected,minimum] of [
  ["36/11", q(9n,11n),52912433n,4574840n],
  ["16/5", q(4n,5n),53958824n,6218506n],
  ["3", q(3n,4n),56836397n,10738588n]
]) {
  const ml=capped(m0,ratio), mh=capped(m1,ratio);
  const ll=mul(div(pi0,q(2n)),sub(ml,q(1n,2n)));
  const hh=mul(div(pi1,q(2n)),sub(mh,q(1n,2n)));
  assert(lt(q(expected,100000000n),ml)&&lt(mh,q(expected+1n,100000000n)));
  assert(lt(q(minimum,100000000n),ll)&&lt(hh,q(minimum+1n,100000000n)));
  show("Fejer threshold at cap "+cap,ml,mh);
  show("Count at half threshold, cap "+cap,ll,hh);
}
show('pi/2 * (m(2)-0.40)',t0,t1);
show('32/pi',div(q(32n),pi1),div(q(32n),pi0));
})();

// Section 3.4. Exact finite checks of Fourier recovery and the omitted-cutoff
// construction. Use exp(i*pi*alpha)=(3+4i)/5. The powers below carry the
// numerators of exp(i*pi*k*alpha) and exp(2i*pi*k*alpha).
// The Fourier reconstruction argument for bounded densities is analytic.
(function checkSampling(){
  const K=64;
  let x=1n,y=0n,den=1n;
  const modes=[];
  for(let k=0;k<=K;k++){
    const cos=x*x-y*y, sin=2n*x*y;
    assert(x!==0n && (k===0 || sin!==0n));
    modes.push({cos,sin,den,x,y});
    [x,y]=[3n*x-4n*y,4n*x+3n*y]; den*=25n;
  }
  // Evaluate all the triangular averages j H_{j*pi}*f, with Fourier
  // coefficients scaled to clear the exact denominators at the two centers.
  function means(a) {
    return Array.from({length:K+2},(_,j)=>a.slice(0,j).reduce(
      (s,t,k)=>s+BigInt(j-k)*t,0n));
  }
  function second(v,k){return v[k+1]-2n*v[k]+v[k-1];}
  const a=modes.map(({den},k)=>BigInt(1+k-5*k*k)*den);
  const b=modes.map(({den},k)=>BigInt(3*k*k-4*k)*den);
  const atShift=(u,v,k)=>{
    const {cos,sin,den}=modes[k], h=cos*u+sin*v;
    assert.equal(h%den,0n);return h/den;
  };
  const s=means(a),t=means(a.map((u,k)=>atShift(u,b[k],k)));
  assert.equal(s[1],a[0]);assert.equal(t[1],a[0]);
  for(let k=1;k<=K;k++){
    const {cos,sin,den}=modes[k];
    const recovered=second(s,k);
    assert.equal(recovered,a[k]);
    assert.equal(den*second(t,k)-cos*recovered,sin*b[k]);
  }
  // Clear all three cosine denominators by the same signed integer.
  // At each grid the scaled means are supported at the omitted index.
  for(let j=1;j<K;j++){
    const d=modes[j-1].x*modes[j].x*modes[j+1].x;
    const v=Array(K+1).fill(0n),w=v.slice();
    for(let k=j-1;k<=j+1;k++){
      const {x,y}=modes[k];
      v[k]=(k===j ? -2n : 1n)*d;
      w[k]=atShift(v[k],(v[k]/x)*y,k);
    }
    for(const z of [means(v),means(w)]){
      for(let i=1;i<z.length;i++)assert.equal(z[i],i===j?d:0n);
    }
  }
  console.log("Exact finite sampling checks passed for "+K+" harmonics and "+(K-1)+" omitted cutoffs.");
})();

// Supplement: optional audit of the fixed review table. The file has
// simple comma-separated numeric fields with no quotes. Only the
// constants above use directed rounding. This part uses double precision.
function auditCsv(source) {
  const lines=source.replace(/^\uFEFF/,"").trim().split(/\r?\n/);
  const cols="P,V_P,V3_three_square_sum,Z_multiplier_sum,Pi_prime_side,Z_minus_Pi,V3_minus_Z,primes_in_cell,a_P,Pi_with_cell_emptied";
  const header=lines.shift();
  const extended=header===cols+",M2_at_P_plus_1";
  if(!extended) assert.equal(header,cols);
  assert.equal(lines.length,1951);
  const rows=lines.map((line,i)=>{
    const cells=line.split(",");
    assert(cells.length===(extended?11:10) && cells.every(v=>v.trim()!==""));
    const r=cells.map(Number);
    assert(r.every(Number.isFinite) && r[0]===100+i);
    return r;
  });
  const top=2052**2;
  const composite=new Uint8Array(top+1), Lambda=new Float64Array(top+1);
  for (let p=2;p<=top;p++) if(!composite[p]) {
    for (let j=p*p;j<=top;j+=p) composite[j]=1;
    const lp=Math.log(p);
    for (let j=p;j<=top;j*=p) Lambda[j]=lp;
  }
  // Stable form K(t) + (K(t-2)+K(t+2))/2 at removable singularities.
  function K(t) {
    return t===0 ? 0.5 : Math.sin(Math.PI*t/2)/(Math.PI*t);
  }
  function g(t) { return K(t)+(K(t-2)+K(t+2))/2; }
  let error=0, maxV=-Infinity, where=0, high=0, above=0;
  const peaks=[0,0,0,0];
  let sumEmpty=0, minEmpty=Infinity;
  for (let i=0;i<rows.length;i++) {
    const [p,v,triple,z,q,dz,dv,count,a,empty]=rows[i];
    const lo=p*p,hi=(p+2)**2;
    let primes=0,mass=0;
    for (let j=lo+1;j<hi;j++) {
      if (!composite[j]) primes++;
      if (Lambda[j]) mass+=Lambda[j]*g(p*Math.log(j/lo)-2)/Math.sqrt(j);
    }
    assert.equal(primes,count,"prime count at "+p);
    assert(Math.abs(a-count*Math.log(p)/p)<5.01e-6);
    error=Math.max(error,Math.abs(empty-q-mass));
    assert(Math.abs(z-q-dz)<1.1e-8 && Math.abs(triple-z-dv)<1.1e-8);
    // The final two rows require values of V outside the file.
    if (i+2<rows.length) {
      const predicted=(v+2*rows[i+1][1]+rows[i+2][1])/2;
      assert(Math.abs(predicted-triple)<1.1e-8);
    }
    peaks[0]=Math.max(peaks[0],Math.abs(dz));
    peaks[1]=Math.max(peaks[1],Math.abs(dv));
    if (p>=1000) {
      peaks[2]=Math.max(peaks[2],Math.abs(dz));
      peaks[3]=Math.max(peaks[3],Math.abs(dv));
      if (v>0.04) above++;
    }
    if (p>=500 && v>maxV) {maxV=v; where=p;}
    // None of the reported values are within rounding distance of c*.
    assert(Math.abs(v-0.178979744472)>1e-7);
    if (v>0.178979744472) high++;
    sumEmpty+=empty;
    minEmpty=Math.min(minEmpty,empty);
  }
  assert(error<5.4e-8);
  assert(Math.abs(peaks[0]-2.138e-5)<5e-9 && Math.abs(peaks[1]-0.017623)<5e-7);
  assert(peaks[2]<8e-8 && peaks[3]<0.00333);
  assert(where===600 && Math.abs(maxV-0.16420288)<5.01e-9 && high===7 && above===178);
  assert(minEmpty>1.536 && Math.abs(sumEmpty/rows.length-1.6310)<5e-5);
  if(extended) {
    const pn=rows.filter(r=>!composite[r[0]]);
    assert.equal(pn.length,284);
    for(const [group,idx,val] of [[rows,136,.159954944899],[pn,137,.121052678614],[rows.slice(900),1279,.083432410567]]) {
      const best=group.reduce((a,b)=>a[10]>b[10]?a:b);
      assert.equal(best[0],idx);
      assert(Math.abs(best[10]-val)<1e-10);
      console.log(group.length+" rows, max M2: "+best[10]+" at P = "+best[0]);
    }
  }
  console.log("Table audit passed for "+rows.length+" roots, including "+(rows.length-2)+" adjacent triples.");
  console.log("Maximum arithmetic increment error: "+error.toExponential(6));
  console.log("Maximum V for 500 <= n <= 2050: "+maxV+" at n = "+where);
  console.log("Observed error maxima (all, then n >= 1000): "+peaks.join(", "));
}
if (process.argv.length>2) {
  assert.equal(process.argv.length,3,"Expected a single CSV path");
  auditCsv(require("node:fs").readFileSync(process.argv[2],"utf8"));
}
console.log("All numerical checks passed.");
