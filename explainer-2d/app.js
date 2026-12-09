{
const W0=1.5,H0=1,h=0.01,nx=151,ny=101,N=nx*ny,PI=Math.PI;
const len=Math.hypot;
const cir=(x,y,cx,cy,r)=>len(x-cx,y-cy)-r;
const ell=(x,y,cx,cy,a,b)=>(len((x-cx)/a,(y-cy)/b)-1)*Math.min(a,b);
const rrect=(x,y,cx,cy,bx,by,r)=>{const qx=Math.abs(x-cx)-bx+r,qy=Math.abs(y-cy)-by+r;return len(Math.max(qx,0),Math.max(qy,0))+Math.min(Math.max(qx,qy),0)-r};
const cap=(x,y,ax,ay,bx,by,r)=>{const px=x-ax,py=y-ay,dx=bx-ax,dy=by-ay,t=Math.max(0,Math.min(1,(px*dx+py*dy)/(dx*dx+dy*dy)));return len(px-dx*t,py-dy*t)-r};
const smin=(a,b,k)=>{const q=Math.max(k-Math.abs(a-b),0)/k;return Math.min(a,b)-q*q*k/4};
const wrap2=a=>Math.atan2(Math.sin(a),Math.cos(a));
const SHAPES={
 face:{name:'Face',f:(x,y)=>Math.max(ell(x,y,.75,.5,.62,.44),-cir(x,y,.5,.4,.085),-cir(x,y,1,.4,.085),-cap(x,y,.6,.7,.9,.7,.045)),g:[[[.75,.1],[.75,.33],[.75,.58]]]},
 bracket:{name:'Bracket',f:(x,y)=>Math.max(rrect(x,y,.75,.5,.64,.42,.14),-cir(x,y,1.02,.5,.17)),sm:1,g:[[[.3,.06],[.55,.5],[.3,.94]]]},
 peanut:{name:'Peanut',f:(x,y)=>smin(cir(x,y,.45,.5,.34),cir(x,y,1.1,.5,.3),.25),g:[[[.76,.22],[.8,.5],[.76,.78]]]}
};
const STEPS=[
 {t:'Input mesh',s:'clean up',d:'<p><strong>What happens.</strong> The scan, sculpt or photogrammetry mesh is repaired (non-manifold parts, holes, self-intersections) and usually isotropically remeshed to even, well-shaped triangles, often decimated to 50–200k faces first.</p><p><strong>What it solves.</strong> Every later step solves equations on these triangles. Slivers and noise make the field jitter and the solvers stall. On the plate this mesh is only drawn; the solver works on a regular grid.</p><p><strong>Read.</strong> Botsch &amp; Kobbelt, isotropic remeshing (2004); the preprocessing in <a href="https://vcg-legacy.isti.cnr.it/Publications/2021/PNACT21/ReliableQuad.pdf">QuadWild (2021)</a>.</p>'},
 {t:'Features and guides',s:'constraints',d:'<p><strong>What happens.</strong> Sharp creases (by dihedral angle), open boundaries and user strokes are collected. Each one says “edges must run along here.”</p><p><strong>What it solves.</strong> It is the artist’s intent. Without it the solver follows curvature only, which puts loops in the wrong place on faces, hands and hard-surface bevels.</p><p><strong>Try it.</strong> Drag across the plate. The stroke is clipped to the shape, fixed in the field solve, extended along the field from both ends, and becomes a patch border.</p>'},
 {t:'Cross field',s:'direction + poles',d:'<p><strong>What happens.</strong> Each point gets a cross (four directions 90° apart), made as smooth as possible while matching boundaries and guides. Where it cannot be smooth, singularities appear: valence 3 (mint) or 5 (sky) poles. The plate solves a harmonic “4θ power field” with the constraints held fixed, then finds poles by measuring how far the field turns around each grid cell.</p><p><strong>What it solves.</strong> It sets the direction of every edge loop and where poles go.</p><p><strong>Read.</strong> MIQ (2009), Knöppel et al. (2013), the <a href="https://cims.nyu.edu/~dzorin/papers/bommes2013qmg.pdf">quad meshing survey</a>; learned: <a href="https://dl.acm.org/doi/10.1145/3731159">NeurCross</a>, <a href="https://github.com/QiujieDong/CrossGen/">CrossGen</a>, <a href="https://arxiv.org/pdf/2605.26062">CrossLift</a>.</p>'},
 {t:'Layout',s:'T-mesh',d:'<p><strong>What happens.</strong> Separatrices are traced from every pole, and guides are extended from their ends, until each line hits a boundary, a guide or another line (a “motorcycle graph”). The plate turns these lines into a graph: nodes at poles, T-junctions and boundary hits, arcs between them. It finds the faces by walking half-edges and marks a corner wherever a face border turns more than about 50°.</p><p><strong>What it solves.</strong> It cuts the shape into patches with exactly four corners, so each can become a regular grid. A hatched patch does not have four corners, usually because a trace ended somewhere awkward.</p><p><strong>Read.</strong> <a href="https://vcg-legacy.isti.cnr.it/Publications/2021/PNACT21/ReliableQuad.pdf">QuadWild (2021)</a>, <a href="https://www.graphics.rwth-aachen.de/media/papers/336/SimplerQuadLayouts.pdf">relaxed singularities (2021)</a>.</p>'},
 {t:'Quantize',s:'integer edge counts',d:'<p><strong>What happens.</strong> Every arc gets a whole number of edges, shown as ticks and labels. Each patch adds two rules: opposite sides must have the same total. The plate solves a least-squares problem that keeps each count near arc length ÷ target length under those rules, fixes the counts closest to whole numbers, re-solves, and repeats. That greedy rounding is the MIQ-era strategy. Bi-MDF (2023) solves the same problem exactly as a min-cost flow.</p><p><strong>What it solves.</strong> Switch to “Round one by one” to round each arc on its own. Patches whose opposite sides no longer match turn hatched and cannot be filled.</p><p><strong>Read.</strong> Quantized Global Parametrization (2015), <a href="https://github.com/cgg-bern/quadwild-bimdf">Bi-MDF code</a>.</p>'},
 {t:'Quads',s:'fill + relax',d:'<p><strong>What happens.</strong> Each patch becomes an n × m grid by Coons (transfinite) interpolation of its four subdivided sides, then its interior gets a few Laplacian smoothing passes. Shared arcs are subdivided once, so neighbouring patches meet vertex to vertex, T-junctions included. The result is a real, conforming quad mesh.</p><p><strong>What it solves.</strong> It turns layout and counts into connectivity. In the global-parametrization route, QEx does this job by reading quads off an integer-grid map.</p><p><strong>Read.</strong> <a href="https://www.vci.rwth-aachen.de/publication/03204/">QEx (2013)</a>, <a href="https://arxiv.org/abs/2507.15404">Ray (2025)</a>, <a href="https://cims.nyu.edu/gcl/papers/pattern-based-quadrangulation.pdf">pattern-based patches (2014)</a> for patches whose sides cannot match.</p>'}
];
const FLV=[
 {t:'Global parametrization',p:'The RWTH/Bommes–Campen line. It gives the coarsest, best-aligned layouts and is the most sensitive to defects in the map.',r:[['Clean + features',''],['Cross field','MIQ, Knöppel; guides as constraints'],['Seamless (u, v) map','cut graph, integer transitions'],['Quantize','QGP 2015 → Bi-MDF 2023',1],['Extract','QEx 2013, Ray 2025'],['Relax','project to surface']],g:'Global alignment, few poles, LOD by rescaling',w:'Heavy solves; small defects in the map break extraction',l:'<a href="https://www.graphics.rwth-aachen.de/media/papers/ecbk2014_print.pdf">Level-of-detail quad meshing</a>, <a href="https://www.graphics.rwth-aachen.de/media/papers/esck2016_600dpi.pdf">interactive control (2016)</a>'},
 {t:'Patch-based layout',p:'QuadWild and QRemeshify. Features and guides become patch borders directly, so it fits a guide-driven tool. This is the route the plate runs.',r:[['Remesh + feature lines',''],['Cross field','feature-aligned'],['Trace patches','separatrices and guides cut the surface',1],['Edge counts','ILP or Bi-MDF per side'],['Fill patches','grid or pattern quads'],['Smooth','']],g:'Robust, predictable, guides map one-to-one onto loops',w:'Patch tracing can produce many small patches; quality depends on the cleanup step',l:'<a href="https://vcg-legacy.isti.cnr.it/Publications/2021/PNACT21/ReliableQuad.pdf">QuadWild</a>, <a href="https://github.com/cgg-bern/quadwild-bimdf">quadwild-bimdf</a>, <a href="https://cims.nyu.edu/gcl/papers/DDQ-Paper.pdf">data-driven patches</a>'},
 {t:'Local (Instant Meshes style)',p:'Instead of a global map, each vertex snaps to a local lattice, smoothed over a multiresolution hierarchy. It is extremely fast and suits brushes.',r:[['Orientation field','local smoothing, multires'],['Position field','snap to local grid',1],['Extract graph','merge lattice points'],['Fix up','QuadriFlow: flow on poles']],g:'Interactive speed, brush strokes for direction and position',w:'More poles, some triangles and pentagons, less clean loops',l:'<a href="https://history.siggraph.org/?p=210382">Instant Field-Aligned Meshes</a>, QuadriFlow (2018)'},
 {t:'Learned',p:'Two kinds: networks that predict the field and plug into the routes above, and generative models that emit faces directly as tokens.',r:[['Learned field','NeurCross, CrossGen, CrossLift',1],['→ route 1 or 2','classic quantize + extract'],['or: generate faces','QuadGPT, Q-MAGIC, QuadLink'],['or: agent','QuadLoom: plan, build, check']],g:'Artist-like loops and pole placement',w:'Generative output is low-poly with little control; fields still need the classic back end',l:'<a href="https://arxiv.org/pdf/2509.21420">QuadGPT</a>, <a href="https://arxiv.org/html/2604.27329">SQuadGen</a>, <a href="https://arxiv.org/html/2612.09587">QuadLoom</a>'}
];
const S={shape:'face',guides:[],d:.05,step:5,q:'together'};
let sd,ins,fix,ur,ui,sing=[],seps=[],loops=[],tris=[],G=null,ST=null,err='',U0=0,U1=0,DX=0,DY=0,DM=0,NX=0,NY=0;
const F=(x,y)=>SHAPES[S.shape].f(x,y);
function uAt(x,y){const fx=x/h,fy=y/h,i=Math.floor(fx),j=Math.floor(fy);if(i<0||j<0||i>=nx-1||j>=ny-1)return false;const tx=fx-i,ty=fy-j,k=j*nx+i;let r=0,m=0,w=0,q;
 q=(1-tx)*(1-ty);if(ins[k]){r+=ur[k]*q;m+=ui[k]*q;w+=q}
 q=tx*(1-ty);if(ins[k+1]){r+=ur[k+1]*q;m+=ui[k+1]*q;w+=q}
 q=(1-tx)*ty;if(ins[k+nx]){r+=ur[k+nx]*q;m+=ui[k+nx]*q;w+=q}
 q=tx*ty;if(ins[k+nx+1]){r+=ur[k+nx+1]*q;m+=ui[k+nx+1]*q;w+=q}
 if(w<1e-4)return false;U0=r/w;U1=m/w;return true}
function dirAt(x,y,hx,hy){if(!uAt(x,y))return false;const p=Math.atan2(U1,U0)/4,c=Math.cos(p),s=Math.sin(p),a=c*hx+s*hy,b=-s*hx+c*hy;
 if(Math.abs(a)>=Math.abs(b)){DX=a<0?-c:c;DY=a<0?-s:s}else{DX=b<0?s:-s;DY=b<0?-c:c}DM=Math.hypot(U0,U1);return true}
function adv(x,y,hx,hy,st){if(!dirAt(x,y,hx,hy))return false;const ax=DX,ay=DY;if(!dirAt(x+ax*st/2,y+ay*st/2,ax,ay))return false;NX=x+DX*st;NY=y+DY*st;return true}
function guideSamples(fn){S.guides.forEach((g,gi)=>{for(let a=0;a<g.length-1;a++){const[x0,y0]=g[a],[x1,y1]=g[a+1],L=len(x1-x0,y1-y0);if(L<1e-6)continue;const t=Math.atan2(y1-y0,x1-x0),n=Math.ceil(L/(h*.4));for(let q=0;q<=n;q++)fn(x0+(x1-x0)*q/n,y0+(y1-y0)*q/n,t,gi)}})}
function clipG(p){const o=[];for(let i=0;i<p.length-1;i++){const a=p[i],b=p[i+1],n=Math.max(1,Math.ceil(len(b[0]-a[0],b[1]-a[1])/.01));for(let q=0;q<n;q++)o.push([a[0]+(b[0]-a[0])*q/n,a[1]+(b[1]-a[1])*q/n])}o.push(p[p.length-1].slice());
 let best=[],cur=[];for(const q of o){if(F(q[0],q[1])<-1.2*h)cur.push(q);else{if(cur.length>best.length)best=cur;cur=[]}}if(cur.length>best.length)best=cur;return best}
const defG=()=>SHAPES[S.shape].g.map(g=>SHAPES[S.shape].sm?smooth(g):clipG(g));
function plen(p){let L=0;for(let i=1;i<p.length;i++)L+=len(p[i][0]-p[i-1][0],p[i][1]-p[i-1][1]);return L}

function compute(){
 sd=new Float32Array(N);ins=new Uint8Array(N);fix=new Uint8Array(N);ur=new Float32Array(N);ui=new Float32Array(N);
 const e=.002;
 for(let j=0;j<ny;j++)for(let i=0;i<nx;i++){const k=j*nx+i,x=i*h,y=j*h,v=F(x,y);sd[k]=v;
  if(v<0&&i>0&&j>0&&i<nx-1&&j<ny-1){ins[k]=1;const t=Math.atan2(F(x,y+e)-F(x,y-e),F(x+e,y)-F(x-e,y));ur[k]=Math.cos(4*t);ui[k]=Math.sin(4*t);if(v>-1.6*h)fix[k]=1}}
 guideSamples((x,y,t)=>{const c=Math.cos(4*t),s=Math.sin(4*t),i0=Math.round(x/h),j0=Math.round(y/h);
  for(let dj=-2;dj<=2;dj++)for(let di=-2;di<=2;di++){const i=i0+di,j=j0+dj;if(i<0||j<0||i>=nx||j>=ny)continue;const k=j*nx+i;if(ins[k]&&len(i*h-x,j*h-y)<1.3*h){fix[k]=2;ur[k]=c;ui[k]=s}}});
 const w=1.7;
 for(let it=0;it<700;it++)for(let j=1;j<ny-1;j++)for(let i=1;i<nx-1;i++){const k=j*nx+i;if(!ins[k]||fix[k])continue;let r=0,m=0,c=0;
  if(ins[k+1]){r+=ur[k+1];m+=ui[k+1];c++}if(ins[k-1]){r+=ur[k-1];m+=ui[k-1];c++}if(ins[k+nx]){r+=ur[k+nx];m+=ui[k+nx];c++}if(ins[k-nx]){r+=ur[k-nx];m+=ui[k-nx];c++}
  if(c){ur[k]+=w*(r/c-ur[k]);ui[k]+=w*(m/c-ui[k])}}
 sing=[];const wrap=a=>a>PI?a-2*PI:a<-PI?a+2*PI:a;
 for(let j=0;j<ny-1;j++)for(let i=0;i<nx-1;i++){const k=j*nx+i,K=[k,k+1,k+1+nx,k+nx];if(!K.every(q=>ins[q]))continue;
  const A=K.map(q=>Math.atan2(ui[q],ur[q]));let s=0;for(let q=0;q<4;q++)s+=wrap(A[(q+1)%4]-A[q]);const idx=Math.round(s/(2*PI));
  if(idx){const x=(i+.5)*h,y=(j+.5)*h,v=idx>0?3:5;if(!sing.some(g=>len(g.x-x,g.y-y)<2.5*h))sing.push({x,y,v})}}
 contour();tri();traceSeps();
 err='';G=null;try{G=buildGraph();quantAll()}catch(ex){err='Layout failed: '+ex.message;G=null}
}
function sepDirs(g){const r=3*h,fs=[];for(let a=0;a<120;a++){const al=a/120*2*PI;if(!uAt(g.x+r*Math.cos(al),g.y+r*Math.sin(al))){fs.push(-1);continue}const p=Math.atan2(U1,U0)/4;let b=-1;for(let k=0;k<4;k++)b=Math.max(b,Math.cos(p+k*PI/2-al));fs.push(b)}
 const pk=[];for(let a=0;a<120;a++){const v=fs[a];if(v>.85&&v>=fs[(a+119)%120]&&v>fs[(a+1)%120])pk.push([v,a/120*2*PI])}
 pk.sort((p,q)=>q[0]-p[0]);const out=[];for(const[,al]of pk){if(out.every(o=>Math.abs(wrap2(o-al))>.6))out.push(al);if(out.length>=g.v)break}return out}
function traceSeps(){const occ=new Map(),T=[];
 const mark=(x,y,id,st,dx,dy)=>occ.set(Math.floor(x/h)+Math.floor(y/h)*nx,[id,st,x,y,dx,dy]);
 // perpendicular lines stop within ~1.5h; near-parallel lines only when they practically coincide
 const hit=(x,y,t)=>{const i0=Math.floor(x/h),j0=Math.floor(y/h);for(let dj=-1;dj<=1;dj++)for(let di=-1;di<=1;di++){const o=occ.get(i0+di+(j0+dj)*nx);if(!o||o[0]===t.ign)continue;if(o[0]!==t.id||o[1]<t.st-12){const c=Math.abs(o[4]*t.hx+o[5]*t.hy);if(c<.7||len(o[2]-x,o[3]-y)<.8*h)return true}}return false};
 guideSamples((x,y,t,gi)=>mark(x,y,-1-gi,-1e9,Math.cos(t),Math.sin(t)));
 sing.forEach((g,si)=>{for(const a of sepDirs(g))T.push({id:T.length,si,ign:null,pts:[[g.x,g.y],[g.x+3*h*Math.cos(a),g.y+3*h*Math.sin(a)]],hx:Math.cos(a),hy:Math.sin(a),on:true,st:0,end:'x'})});
 S.guides.forEach((g,gi)=>{for(const e of[0,1]){const a=e?g[g.length-1]:g[0],b=e?g[g.length-2]:g[1];if(F(a[0],a[1])>-3*h)continue;const dx=a[0]-b[0],dy=a[1]-b[1],L=len(dx,dy)||1;
  T.push({id:T.length,si:-1,ign:-1-gi,pts:[[a[0],a[1]]],hx:dx/L,hy:dy/L,on:true,st:0,end:'x'})}});
 for(let r=0;r<3000;r++){let any=false;for(const t of T){if(!t.on)continue;any=true;const p=t.pts[t.pts.length-1];
  if(!adv(p[0],p[1],t.hx,t.hy,.6*h)){t.on=false;continue}const x=NX,y=NY;t.hx=DX;t.hy=DY;t.st++;
  if(F(x,y)>-.2*h){t.pts.push([x,y]);t.on=false;t.end='b';continue}
  const s2=sing.find((g,gi)=>gi!==t.si&&len(g.x-x,g.y-y)<1.5*h);if(s2){t.pts.push([s2.x,s2.y]);t.on=false;t.end='p';continue}
  if(t.st>3&&hit(x,y,t)){t.pts.push([x,y]);t.on=false;t.end='h';continue}
  mark(x,y,t.id,t.st,t.hx,t.hy);t.pts.push([x,y])}if(!any)break}
 seps=T}
function contour(){const pos=k=>[(k%nx)*h,Math.floor(k/nx)*h];
 const ept=(ka,kb)=>{if(ka>kb){const z=ka;ka=kb;kb=z}const a=sd[ka],b=sd[kb],t=a/(a-b),p=pos(ka),q=pos(kb);return{k:ka*N+kb,p:[p[0]+(q[0]-p[0])*t,p[1]+(q[1]-p[1])*t]}};
 const sg=[];for(let j=0;j<ny-1;j++)for(let i=0;i<nx-1;i++){const k=j*nx+i,K=[k,k+1,k+1+nx,k+nx],pts=[];
  for(let e=0;e<4;e++){const a=K[e],b=K[(e+1)%4];if((sd[a]<0)!==(sd[b]<0))pts.push(ept(a,b))}
  if(pts.length>=2)sg.push([pts[0],pts[1]]);if(pts.length===4)sg.push([pts[2],pts[3]])}
 const adj=new Map();sg.forEach((s,i)=>{for(const e of s){if(!adj.has(e.k))adj.set(e.k,[]);adj.get(e.k).push(i)}});
 const used=new Uint8Array(sg.length);loops=[];
 for(let i=0;i<sg.length;i++){if(used[i])continue;used[i]=1;const L=[sg[i][0].p,sg[i][1].p],k0=sg[i][0].k;let ck=sg[i][1].k;
  for(let g=0;g<50000&&ck!==k0;g++){const j=(adj.get(ck)||[]).find(q=>!used[q]);if(j===undefined)break;used[j]=1;const s=sg[j],o=s[0].k===ck?s[1]:s[0];ck=o.k;if(ck!==k0)L.push(o.p)}
  if(L.length>10)loops.push(L)}}
function tri(){let s=11;const rnd=()=>(s=s*16807%2147483647)/2147483647;const t=.04,rows=Math.ceil(1/(t*.866))+2,cols=Math.ceil(1.5/t)+2,P=[];
 for(let j=0;j<rows;j++){P.push([]);for(let i=0;i<cols;i++)P[j].push([i*t+(j%2)*t/2+(rnd()-.5)*t*.55,j*t*.866+(rnd()-.5)*t*.55])}
 tris=[];const ok=p=>F(p[0],p[1])<.004;
 for(let j=0;j<rows-1;j++)for(let i=0;i<cols-1;i++){const a=P[j][i],b=P[j][i+1],c=P[j+1][i],d=P[j+1][i+1];const T=j%2?[[a,d,c],[a,b,d]]:[[a,b,c],[b,d,c]];for(const q of T)if(q.every(ok))tris.push(q)}}

// ---- layout graph: curves -> nodes + arcs -> half-edges -> faces with 4 corners
const headAng=p=>{let acc=0;for(let i=1;i<p.length;i++){acc+=len(p[i][0]-p[i-1][0],p[i][1]-p[i-1][1]);if(acc>=3*h||i===p.length-1)return Math.atan2(p[i][1]-p[0][1],p[i][0]-p[0][0])}return 0};
function segX(a,b,c,d){const r0=b[0]-a[0],r1=b[1]-a[1],s0=d[0]-c[0],s1=d[1]-c[1],den=r0*s1-r1*s0;if(Math.abs(den)<1e-12)return null;const qx=c[0]-a[0],qy=c[1]-a[1],t=(qx*s1-qy*s0)/den,u=(qx*r1-qy*r0)/den;return t>0&&t<1&&u>0&&u<1?[a[0]+r0*t,a[1]+r1*t,t,u]:null}
function pip(poly,x,y){let c=false;for(let i=0,j=poly.length-1;i<poly.length;j=i++){const a=poly[i],b=poly[j];if((a[1]>y)!==(b[1]>y)&&x<(b[0]-a[0])*(y-a[1])/(b[1]-a[1])+a[0])c=!c}return c}
function buildGraph(){
 const curves=[];
 loops.forEach(L=>curves.push({pts:L,closed:1,sp:[],kind:'b'}));
 S.guides.forEach(g=>curves.push({pts:g,closed:0,sp:[],kind:'g'}));
 seps.forEach(t=>{if(t.pts.length>=2)curves.push({pts:t.pts,closed:0,sp:[],kind:'s',t})});
 const nodes=[],nn=(x,y,p)=>(nodes.push({x,y,p}),nodes.length-1),pn=sing.map(g=>nn(g.x,g.y,g.v));
 const proj=(x,y,c0,lo,hi)=>{let b=null;curves.forEach((c,ci)=>{const P=c.pts,n=P.length,m=c.closed?n:n-1;for(let i=0;i<m;i++){if(ci===c0&&i>=lo&&i<=hi)continue;const a=P[i],q=P[(i+1)%n],dx=q[0]-a[0],dy=q[1]-a[1],L2=dx*dx+dy*dy||1e-12;let t=((x-a[0])*dx+(y-a[1])*dy)/L2;t=Math.max(0,Math.min(1,t));const px=a[0]+dx*t,py=a[1]+dy*t,d=len(px-x,py-y);if(!b||d<b.d)b={ci,s:i+t,x:px,y:py,d}}});return b};
 curves.forEach((c,ci)=>{if(c.closed)return;const P=c.pts,n=P.length,t=c.t;
  for(const e of[0,1]){const s=e?n-1:0,x=P[s][0],y=P[s][1];let id;
   if(t&&!e&&t.si>=0)id=pn[t.si];
   else if(t&&e&&t.end==='p'){let bi=0,bd=1e9;sing.forEach((g,i)=>{const d=len(g.x-x,g.y-y);if(d<bd){bd=d;bi=i}});id=pn[bi]}
   else{id=nn(x,y,0);const need=(t&&e&&(t.end==='b'||t.end==='h'))||(c.kind==='g'&&F(x,y)>-3*h);
    if(need){const pr=e?proj(x,y,ci,n-14,n):proj(x,y,ci,0,13);if(pr&&pr.d<6*h){curves[pr.ci].sp.push({s:pr.s,id});nodes[id].x=pr.x;nodes[id].y=pr.y}}}
   c.sp.push({s,id})}});
 const gc=curves.filter(c=>c.kind==='g');
 for(let a=0;a<gc.length;a++)for(let b=a+1;b<gc.length;b++){const P=gc[a].pts,Q=gc[b].pts;for(let i=0;i<P.length-1;i++)for(let j=0;j<Q.length-1;j++){const r=segX(P[i],P[i+1],Q[j],Q[j+1]);if(r){const id=nn(r[0],r[1],0);gc[a].sp.push({s:i+r[2],id});gc[b].sp.push({s:j+r[3],id})}}}
 const par=nodes.map((_,i)=>i),fd=i=>par[i]===i?i:(par[i]=fd(par[i]));
 for(let i=0;i<nodes.length;i++)for(let j=0;j<i;j++)if(len(nodes[i].x-nodes[j].x,nodes[i].y-nodes[j].y)<2*h){const a=fd(i),b=fd(j);if(a!==b){if(nodes[a].p)par[b]=a;else par[a]=b}}
 const arcs=[];
 curves.forEach(c=>{const P=c.pts,n=P.length,sp=c.sp.map(o=>({s:o.s,id:fd(o.id)})).sort((a,b)=>a.s-b.s);if(!sp.length)return;
  const m=c.closed?sp.length:sp.length-1;
  for(let q=0;q<m;q++){const A=sp[q],B=sp[(q+1)%sp.length];const s1=A.s;let s2=B.s;if(c.closed&&q===sp.length-1)s2+=n;
   const pts=[[nodes[A.id].x,nodes[A.id].y]];for(let i=Math.floor(s1)+1;i<s2;i++)pts.push(P[i%n]);pts.push([nodes[B.id].x,nodes[B.id].y]);
   const L=plen(pts);if(A.id===B.id&&L<4*h)continue;if(L<1e-9)continue;arcs.push({a:A.id,b:B.id,pts,L,kind:c.kind})}});
 let arcs2=arcs,gr=facesFrom(nodes,arcs2);
 const nbad=g=>g.faces.reduce((s,f)=>s+(f.sides?0:Math.abs(f.A)),0);
 for(let it=0;it<16;it++){const bad=gr.faces.filter(f=>!f.sides),b0=nbad(gr);if(!bad.length)break;let fixed=false;
  for(const f of bad){const cand=[...new Set(f.cyc.map(j=>gr.H[j].k))].filter(k=>arcs2[k].kind==='s').sort((x,y)=>arcs2[x].L-arcs2[y].L).slice(0,10);
   for(const k of cand){const tr=prune(nodes,arcs2.filter((_,i)=>i!==k)),g2=facesFrom(nodes,tr);if(nbad(g2)<b0-1e-5){arcs2=tr;gr=g2;fixed=true;break}}if(fixed)break}
  if(!fixed)break}
 return{nodes,arcs:arcs2,H:gr.H,faces:gr.faces}}
function prune(nodes,arcs){let a=arcs;for(let r=0;r<50;r++){const deg=new Map();for(const e of a){deg.set(e.a,(deg.get(e.a)||0)+1);deg.set(e.b,(deg.get(e.b)||0)+1)}
 const b=a.filter(e=>!(e.kind==='s'&&((deg.get(e.a)===1&&!nodes[e.a].p)||(deg.get(e.b)===1&&!nodes[e.b].p))));if(b.length===a.length)break;a=b}return a}
function facesFrom(nodes,arcs){
 const H=[];arcs.forEach((a,k)=>{H.push({k,f:a.a,t:a.b,pts:a.pts},{k,f:a.b,t:a.a,pts:a.pts.slice().reverse()})});
 H.forEach(e=>{e.o=headAng(e.pts)});H.forEach((e,i)=>{e.inA=H[i^1].o+PI});
 const out=new Map();H.forEach((e,i)=>{if(!out.has(e.f))out.set(e.f,[]);out.get(e.f).push(i)});
 for(const l of out.values())l.sort((p,q)=>H[p].o-H[q].o);
 const next=i=>{const l=out.get(H[i].t),p=l.indexOf(i^1);return l[(p-1+l.length)%l.length]};
 const seen=new Uint8Array(H.length),all=[];
 for(let i=0;i<H.length;i++){if(seen[i])continue;const cyc=[];let j=i;while(!seen[j]){seen[j]=1;cyc.push(j);j=next(j)}
  const poly=[];cyc.forEach(j=>{const p=H[j].pts;for(let q=0;q<p.length-1;q++)poly.push(p[q])});let A=0;for(let q=0;q<poly.length;q++){const a=poly[q],b=poly[(q+1)%poly.length];A+=a[0]*b[1]-b[0]*a[1]}all.push({cyc,poly,A:A/2})}
 if(!all.length)return{H,faces:[]};
 let mi=0;all.forEach((f,i)=>{if(Math.abs(f.A)>Math.abs(all[mi].A))mi=i});const sg=-Math.sign(all[mi].A);
 const faces=[];
 all.forEach((f,i)=>{if(i===mi||Math.sign(f.A)!==sg||Math.abs(f.A)<1e-6)return;
  let xa=1e9,ya=1e9,xb=-1e9,yb=-1e9;for(const p of f.poly){xa=Math.min(xa,p[0]);ya=Math.min(ya,p[1]);xb=Math.max(xb,p[0]);yb=Math.max(yb,p[1])}
  let inn=0,outn=0;for(let y=Math.ceil(ya/h)*h;y<yb;y+=2*h)for(let x=Math.ceil(xa/h)*h;x<xb;x+=2*h)if(pip(f.poly,x,y)){if(F(x,y)<.5*h)inn++;else outn++}
  if(outn>=inn)return;
  if(outn>2){f.bad='encloses a hole';faces.push(f);return}
  const c=f.cyc,k=c.length,cr=[];for(let q=0;q<k;q++){const nd=nodes[H[c[q]].f];let sec=((H[c[(q-1+k)%k]^1].o-H[c[q]].o)%(2*PI)+2*PI)%(2*PI);if(sec<1e-6)sec=2*PI;if(sec<(nd.p?1.5*2*PI/nd.p:.75*PI))cr.push(q)}
  f.nc=cr.length;if(cr.length!==4){f.bad=cr.length+' corners';faces.push(f);return}
  f.sides=[0,1,2,3].map(s=>{const a=cr[s],b=cr[(s+1)%4],o=[];for(let q=a;q!==b;q=(q+1)%k)o.push(c[q]);return o});faces.push(f)});
 return{H,faces}}

// ---- quantization: integer count per arc, opposite sides of each patch equal
function kkt(fr,cons,t,w,fx){const f=fr.length,col=new Map(fr.map((k,i)=>[k,i])),rows=cons.filter(r=>{for(const k of r.keys())if(col.has(k))return true;return false});
 const n=f+rows.length,M=[];for(let i=0;i<n;i++)M.push(new Float64Array(n+1));
 fr.forEach((k,i)=>{M[i][i]=2*w[k];M[i][n]=2*w[k]*t[k]});
 rows.forEach((r,ri)=>{const R=f+ri;for(const[k,v]of r){if(col.has(k)){const c=col.get(k);M[R][c]+=v;M[c][R]+=v}else M[R][n]-=v*fx[k]}});
 const piv=new Int32Array(n).fill(-1);let row=0;
 for(let c=0;c<n&&row<n;c++){let b=row,bv=Math.abs(M[row][c]);for(let r=row+1;r<n;r++){const v=Math.abs(M[r][c]);if(v>bv){bv=v;b=r}}if(bv<1e-9)continue;
  const tmp=M[row];M[row]=M[b];M[b]=tmp;const pr=M[row],d=pr[c];for(let j=c;j<=n;j++)pr[j]/=d;
  for(let r=0;r<n;r++){if(r===row)continue;const rr=M[r],q=rr[c];if(!q)continue;for(let j=c;j<=n;j++)rr[j]-=q*pr[j]}piv[c]=row;row++}
 const x=new Float64Array(f);for(let c=0;c<f;c++)x[c]=piv[c]>=0?M[piv[c]][n]:t[fr[c]];return x}
function quantize(A,cons,t){const fx=new Array(A).fill(null),w=t.map(v=>1/Math.max(v,1)),used=new Uint8Array(A);
 cons.forEach(r=>{for(const k of r.keys())used[k]=1});for(let k=0;k<A;k++)if(!used[k])fx[k]=Math.max(1,Math.round(t[k]));
 for(let it=0;it<300;it++){const fr=[];for(let k=0;k<A;k++)if(fx[k]===null)fr.push(k);if(!fr.length)break;
  const x=kkt(fr,cons,t,w,fx),c=fr.map((k,i)=>{const r=Math.max(1,Math.round(x[i]));return[Math.abs(x[i]-r),k,r]}).sort((a,b)=>a[0]-b[0]);
  const m=fr.length<=80?Math.max(1,c.filter(e=>e[0]<1e-6).length):Math.max(1,Math.ceil(fr.length*.1),Math.min(c.filter(e=>e[0]<.1).length,Math.ceil(fr.length*.3)));
  for(let i=0;i<m&&i<c.length;i++)fx[c[i][1]]=c[i][2]}
 // repair: push a +-1 change along a path of patches (augmenting path, the idea Bi-MDF makes exact)
 const inR=Array.from({length:A},()=>[]);cons.forEach((r,ri)=>{for(const[k,v]of r)inR[k].push([ri,v])});
 const res=cons.map(r=>{let s=0;for(const[k,v]of r)s+=v*fx[k];return s}),dead=new Set();
 for(let it=0;it<400;it++){const r0=res.findIndex((v,i)=>v!==0&&!dead.has(i));if(r0<0)break;
  const par=new Map([[r0,null]]),Q=[[r0,-Math.sign(res[r0])]];let done=null;
  for(let qi=0;qi<Q.length&&!done;qi++){const[r,dl]=Q[qi];
   for(const[k,v]of cons[r]){if(Math.abs(v)!==1)continue;const D=dl*v;if(fx[k]+D<1)continue;const oth=inR[k].filter(e=>e[0]!==r);
    if(!oth.length){done=[r,k,D];break}const[r2,v2]=oth[0],e=v2*D;
    if(res[r2]!==0&&Math.sign(res[r2])===-Math.sign(e)){done=[r,k,D];break}
    if(!par.has(r2)){par.set(r2,[r,k,D]);Q.push([r2,-e])}}}
  if(!done){dead.add(r0);continue}
  let step=done;while(step){const[r,k,D]=step;fx[k]+=D;for(const[ri,v]of inR[k])res[ri]+=v*D;step=par.get(r)}}
 return fx}
function sampleArc(p,n){const cum=[0];for(let i=1;i<p.length;i++)cum.push(cum[i-1]+len(p[i][0]-p[i-1][0],p[i][1]-p[i-1][1]));const L=cum[cum.length-1],o=[];let j=0;
 for(let q=0;q<=n;q++){const s=L*q/n;while(j<p.length-2&&cum[j+1]<s)j++;const sg=cum[j+1]-cum[j]||1,t=Math.min(1,Math.max(0,(s-cum[j])/sg));o.push([p[j][0]+(p[j+1][0]-p[j][0])*t,p[j][1]+(p[j+1][1]-p[j][1])*t])}
 o[0]=p[0].slice();o[n]=p[p.length-1].slice();return o}
function fillFace(f,smp){const H=G.H,sp=f.sides.map(sd=>{const o=[];sd.forEach((j,ii)=>{let p=smp[H[j].k];if(j&1)p=p.slice().reverse();o.push(...(ii?p.slice(1):p))});return o});
 const n=sp[0].length-1,m=sp[1].length-1;if(n<1||m<1||sp[2].length-1!==n||sp[3].length-1!==m)return null;
 const B=sp[0],R=sp[1],T=sp[2].slice().reverse(),L=sp[3].slice().reverse(),P=[];
 for(let j=0;j<=m;j++){const row=[],v=j/m;for(let i=0;i<=n;i++){const u=i/n,c=k=>(1-v)*B[i][k]+v*T[i][k]+(1-u)*L[j][k]+u*R[j][k]-((1-u)*(1-v)*B[0][k]+u*(1-v)*B[n][k]+(1-u)*v*T[0][k]+u*v*T[n][k]);row.push(i===0?L[j]:i===n?R[j]:j===0?B[i]:j===m?T[i]:[c(0),c(1)])}P.push(row)}
 for(let it=0;it<30;it++)for(let j=1;j<m;j++)for(let i=1;i<n;i++){const a=P[j-1][i],b=P[j+1][i],c=P[j][i-1],d=P[j][i+1];P[j][i]=[(a[0]+b[0]+c[0]+d[0])/4,(a[1]+b[1]+c[1]+d[1])/4]}
 return P}
function quantAll(){if(!G)return;const{arcs,H,faces}=G,A=arcs.length,t=arcs.map(a=>a.L/S.d),cons=[];
 faces.forEach(f=>{f.ci=[];if(!f.sides)return;for(const[p,q]of[[0,2],[1,3]]){const r=new Map();for(const j of f.sides[p])r.set(H[j].k,(r.get(H[j].k)||0)+1);for(const j of f.sides[q])r.set(H[j].k,(r.get(H[j].k)||0)-1);for(const[k,v]of[...r])if(!v)r.delete(k);f.ci.push(cons.length);cons.push(r)}});
 G.nN=t.map(v=>Math.max(1,Math.round(v)));G.nT=quantize(A,cons,t);
 const viol=n=>cons.map(r=>{let s=0;for(const[k,v]of r)s+=v*n[k];return s!==0}),vN=viol(G.nN),vT=viol(G.nT);
 G.pN=faces.filter(f=>f.sides&&f.ci.some(c=>vN[c])).length;G.pT=faces.filter(f=>f.sides&&f.ci.some(c=>vT[c])).length;
 const tog=S.q==='together',n=tog?G.nT:G.nN,vv=tog?vT:vN;G.n=n;
 const smp=arcs.map((a,k)=>sampleArc(a.pts,n[k]));G.smp=smp;
 faces.forEach(f=>{f.ok=!!f.sides&&f.ci.every(c=>!vv[c]);f.grid=f.ok?fillFace(f,smp):null;if(f.ok&&!f.grid)f.ok=false});
 // mesh statistics
 const key=p=>Math.round(p[0]*1e7)+','+Math.round(p[1]*1e7),adj=new Map(),bk=new Set();let q=0;
 arcs.forEach((a,k)=>{if(a.kind==='b')smp[k].forEach(p=>bk.add(key(p)))});
 const ed=(a,b)=>{const ka=key(a),kb=key(b);if(!adj.has(ka))adj.set(ka,new Set());if(!adj.has(kb))adj.set(kb,new Set());adj.get(ka).add(kb);adj.get(kb).add(ka)};
 faces.forEach(f=>{const P=f.grid;if(!P)return;const m=P.length-1,nn=P[0].length-1;q+=m*nn;for(let j=0;j<=m;j++)for(let i=0;i<=nn;i++){if(i<nn)ed(P[j][i],P[j][i+1]);if(j<m)ed(P[j][i],P[j+1][i])}});
 let irr=0;for(const[k,s]of adj)if(!bk.has(k)&&s.size!==4)irr++;
 ST={q,v:adj.size,irr,np:faces.length,bad:faces.filter(f=>!f.sides).length}}

// ---- drawing
const cv=document.getElementById('cv'),cx=cv.getContext('2d');let sc=1,ox=0,oy=0,live=null;
const X=x=>ox+x*sc,Y=y=>oy+y*sc;
const pl=(p,close)=>{cx.beginPath();p.forEach((q,i)=>i?cx.lineTo(X(q[0]),Y(q[1])):cx.moveTo(X(q[0]),Y(q[1])));if(close)cx.closePath();cx.stroke()};
const fillPoly=p=>{cx.beginPath();p.forEach((q,i)=>i?cx.lineTo(X(q[0]),Y(q[1])):cx.moveTo(X(q[0]),Y(q[1])));cx.closePath();cx.fill()};
const PAL=['#4a2f5c','#2f4a5c','#5c3a4a','#3a5c4f','#5c4f2f','#3d3466','#5c2f3f','#2f5c5a'];
const hp=document.createElement('canvas');hp.width=hp.height=10;{const g=hp.getContext('2d');g.fillStyle='#2a1420';g.fillRect(0,0,10,10);g.strokeStyle='#ff8fa3';g.lineWidth=1.6;g.beginPath();g.moveTo(-2,12);g.lineTo(12,-2);g.stroke()}
function draw(){const r=cv.getBoundingClientRect(),W=r.width,Ht=r.height,dp=window.devicePixelRatio||1;if(!W||!Ht)return;cv.width=Math.round(W*dp);cv.height=Math.round(Ht*dp);cx.setTransform(dp,0,0,dp,0,0);
 const pad=14;sc=Math.min((W-2*pad)/W0,(Ht-2*pad)/H0);ox=(W-W0*sc)/2;oy=(Ht-H0*sc)/2;cx.clearRect(0,0,W,Ht);cx.lineCap='round';cx.lineJoin='round';
 const st=S.step,c=h*sc+.7,hatch=cx.createPattern(hp,'repeat');
 cx.fillStyle='#24162b';for(let k=0;k<N;k++)if(ins[k])cx.fillRect(X((k%nx)*h-h/2),Y(Math.floor(k/nx)*h-h/2),c,c);
 if(st<=1){cx.strokeStyle=st===0?'#8f7aa8':'rgba(143,122,168,.45)';cx.lineWidth=1;cx.beginPath();for(const t of tris){cx.moveTo(X(t[0][0]),Y(t[0][1]));cx.lineTo(X(t[1][0]),Y(t[1][1]));cx.lineTo(X(t[2][0]),Y(t[2][1]));cx.closePath()}cx.stroke()}
 if(st===2){const g=.03,L=.011;cx.strokeStyle='#a996c0';cx.lineWidth=1.3;cx.beginPath();
  for(let y=g/2;y<H0;y+=g)for(let x=g/2;x<W0;x+=g){if(F(x,y)>-.006||!uAt(x,y))continue;const p=Math.atan2(U1,U0)/4,m=Math.min(1,Math.hypot(U0,U1)*2.5),l=L*(.35+.65*m),a=Math.cos(p)*l,b=Math.sin(p)*l;
   cx.moveTo(X(x-a),Y(y-b));cx.lineTo(X(x+a),Y(y+b));cx.moveTo(X(x+b),Y(y-a));cx.lineTo(X(x-b),Y(y+a))}cx.stroke()}
 if(st>=3&&G){
  G.faces.forEach((f,i)=>{const bad=st===3?!f.sides:!f.ok;cx.fillStyle=bad?hatch:st===3?PAL[i%PAL.length]:st===4?PAL[i%PAL.length]+'99':'#24162b';fillPoly(f.poly)});
  if(st===5){cx.strokeStyle='rgba(255,255,255,.78)';cx.lineWidth=1;cx.beginPath();
   for(const f of G.faces){const P=f.grid;if(!P)continue;const m=P.length-1,n=P[0].length-1;
    for(let j=1;j<m;j++){cx.moveTo(X(P[j][0][0]),Y(P[j][0][1]));for(let i=1;i<=n;i++)cx.lineTo(X(P[j][i][0]),Y(P[j][i][1]))}
    for(let i=1;i<n;i++){cx.moveTo(X(P[0][i][0]),Y(P[0][i][1]));for(let j=1;j<=m;j++)cx.lineTo(X(P[j][i][0]),Y(P[j][i][1]))}}cx.stroke()}
  cx.lineWidth=st===5?1.8:1.6;for(const a of G.arcs){if(a.kind==='b')continue;cx.strokeStyle=a.kind==='g'?'#ff8fa3':'#fff';pl(a.pts)}
  if(st===4){cx.strokeStyle='#fff';cx.lineWidth=1.4;cx.beginPath();G.arcs.forEach((a,k)=>{const s=G.smp[k];for(let q=1;q<s.length-1;q++){const p=s[q],o=s[q-1],nn=s[q+1],dx=nn[0]-o[0],dy=nn[1]-o[1],L=len(dx,dy)||1,tx=-dy/L*5,ty=dx/L*5;cx.moveTo(X(p[0])-tx,Y(p[1])-ty);cx.lineTo(X(p[0])+tx,Y(p[1])+ty)}});cx.stroke();
   cx.font='600 13px Inter,sans-serif';cx.textAlign='center';cx.textBaseline='middle';cx.lineWidth=4;cx.strokeStyle='#1a0f1f';cx.fillStyle='#fff';
   G.arcs.forEach((a,k)=>{if(a.L*sc<44)return;const p=sampleArc(a.pts,2)[1];cx.strokeText(String(G.n[k]),X(p[0]),Y(p[1]));cx.fillText(String(G.n[k]),X(p[0]),Y(p[1]))})}
  if(st===3){cx.fillStyle='#fff';for(const nd of G.nodes){if(nd.p)continue;cx.beginPath();cx.arc(X(nd.x),Y(nd.y),2.6,0,7);cx.fill()}}}
 cx.strokeStyle='#fff';cx.lineWidth=st===1?3:1.8;for(const L of loops)pl(L,true);
 if(st>=1&&st<3){cx.strokeStyle='#ff8fa3';cx.lineWidth=st===1?4:3;S.guides.forEach(g=>pl(g))}
 if(st>=2)for(const g of sing){cx.beginPath();cx.arc(X(g.x),Y(g.y),5.5,0,7);cx.fillStyle=g.v===3?'#7fe0c8':'#8fd3ff';cx.fill();cx.lineWidth=2;cx.strokeStyle='#1a0f1f';cx.stroke()}
 if(live){cx.strokeStyle='#ff8fa3';cx.lineWidth=3;cx.setLineDash([6,5]);pl(live);cx.setLineDash([])}}

// ---- UI
const stepsEl=document.getElementById('steps'),info=document.getElementById('info'),stats=document.getElementById('stats'),shapesEl=document.getElementById('shapes'),qmEl=document.getElementById('qm');
stepsEl.innerHTML=STEPS.map((s,i)=>`<li><button data-i="${i}" aria-pressed="false">${s.t}<span>${s.s}</span></button></li>`).join('');
shapesEl.innerHTML=Object.entries(SHAPES).map(([k,v])=>`<button data-k="${k}" aria-pressed="false">${v.name}</button>`).join('');
document.getElementById('flv').innerHTML=FLV.map(f=>`<div class="fl"><div><h3>${f.t}</h3><p>${f.p}</p></div><div><ol class="route">${f.r.map(s=>`<li${s[2]?' class="key"':''}><b>${s[0]}</b><span>${s[1]}</span></li>`).join('')}</ol><div class="pc"><div><b>Good at</b>${f.g}</div><div><b>Watch out</b>${f.w}</div><div><b>Read</b>${f.l}</div></div></div></div>`).join('');
function ui_(){stepsEl.querySelectorAll('button').forEach(b=>b.setAttribute('aria-pressed',+b.dataset.i===S.step));shapesEl.querySelectorAll('button').forEach(b=>b.setAttribute('aria-pressed',b.dataset.k===S.shape));qmEl.querySelectorAll('button').forEach(b=>b.setAttribute('aria-pressed',b.dataset.q===S.q));
 const s=STEPS[S.step];info.innerHTML=`<h3>${s.t}</h3>${s.d}`;
 const v3=sing.filter(g=>g.v===3).length,v5=sing.length-v3;
 stats.textContent=err?err:G&&ST?`${v3} valence-3 and ${v5} valence-5 poles · ${ST.np} patches, ${ST.bad} without four corners · patches with mismatched sides: ${G.pT} quantized together, ${G.pN} rounded one by one · ${ST.q} quads, ${ST.v} vertices, ${ST.irr} irregular interior vertices`:`${v3} valence-3 and ${v5} valence-5 poles`}
function run(){compute();ui_();draw()}
stepsEl.addEventListener('click',e=>{const b=e.target.closest('button');if(!b)return;S.step=+b.dataset.i;ui_();draw()});
shapesEl.addEventListener('click',e=>{const b=e.target.closest('button');if(!b)return;S.shape=b.dataset.k;S.guides=defG();run()});
qmEl.addEventListener('click',e=>{const b=e.target.closest('button');if(!b)return;S.q=b.dataset.q;if(S.step<4)S.step=4;quantAll();ui_();draw()});
document.getElementById('clear').onclick=()=>{S.guides=[];run()};
document.getElementById('reset').onclick=()=>{S.guides=defG();run()};
const dens=document.getElementById('dens');let raf=0;dens.addEventListener('input',()=>{S.d=+dens.value;if(S.step<4)S.step=5;cancelAnimationFrame(raf);raf=requestAnimationFrame(()=>{quantAll();ui_();draw()})});
const toW=e=>{const r=cv.getBoundingClientRect();return[(e.clientX-r.left-ox)/sc,(e.clientY-r.top-oy)/sc]};
function smooth(p){const o=[p[0]];let acc=0;for(let i=1;i<p.length;i++){acc+=len(p[i][0]-p[i-1][0],p[i][1]-p[i-1][1]);if(acc>=.02){o.push(p[i]);acc=0}}if(o[o.length-1]!==p[p.length-1])o.push(p[p.length-1]);
 for(let r=0;r<2;r++)for(let i=1;i<o.length-1;i++)o[i]=[(o[i-1][0]+2*o[i][0]+o[i+1][0])/4,(o[i-1][1]+2*o[i][1]+o[i+1][1])/4];
 return clipG(o)}
cv.addEventListener('pointerdown',e=>{live=[toW(e)];cv.setPointerCapture(e.pointerId);draw()});
cv.addEventListener('pointermove',e=>{if(!live)return;const p=toW(e),q=live[live.length-1];if(len(p[0]-q[0],p[1]-q[1])>.006){live.push(p);draw()}});
const end=()=>{if(!live)return;const g=smooth(live);live=null;if(g.length>=2&&plen(g)>.06){S.guides.push(g);if(S.step<1)S.step=1;run()}else draw()};
cv.addEventListener('pointerup',end);cv.addEventListener('pointercancel',end);
const ro=new ResizeObserver(draw);ro.observe(cv);
S.guides=defG();run();
}
