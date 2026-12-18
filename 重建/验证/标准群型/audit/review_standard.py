driver="program audit_new\n use iso_exact, only: ik\n use setting_math, only: wk, solve_mod_one\n use standard_identification, only: identify_setting, standard_setting\n use subgroups, only: affine_op\n implicit none\n integer :: mode,n,i,io,state\n integer(wk) :: den,origin(3),scale\n integer(wk), allocatable :: m(:,:),b(:)\n integer(ik) :: prim(3,3)\n type(affine_op),allocatable :: ops(:)\n type(standard_setting)::st\n do\n   read(*,*,iostat=io) mode,n\n   if(io/=0) exit\n   if(mode==1) then\n    allocate(m(n,3),b(n)); read(*,*) scale\n    do i=1,n\n      read(*,*) m(i,:),b(i)\n    end do\n    call solve_mod_one(m,b,scale,origin,den,state)\n    print *,state,den,origin\n    deallocate(m,b)\n   else\n    allocate(ops(n));read(*,*) prim\n    do i=1,n\n      read(*,*) ops(i)%rotation,ops(i)%translation\n    end do\n    call identify_setting(prim,ops,st,state)\n    print *,state,st%number,st%basis,st%origin_numerator,st%origin_denominator\n    deallocate(ops)\n   end if\n end do\nend program"
from pathlib import Path
from itertools import product
from functools import lru_cache
from fractions import Fraction as F
import json,random,subprocess,tempfile,sys
import os
vf = Path(__file__).resolve().parents[1]
src = vf.parents[1] / '源码' / 'src'
sys.path[:0] = [str(vf), str(vf.parent)]
import compare_groups as g, compare_standard as h
r=random.Random(131315); inputs=[]; meta=[]
def line(v):return ' '.join(map(str,v))
def col(x):return tuple(j for column in zip(*x) for j in column)
def modular(a,b,d,expect):
 inputs.extend([f'1 {len(b)}',str(d)]+[line((*row,t)) for row,t in zip(a,b)]);meta.append(('S',expect,a,b,d))
for c in range(120):
 d=r.choice((2,3,5,12,17,4096,49152))
 a=[tuple(r.randrange(-7,8) for j in range(3)) for i in range(r.randrange(1,5))]
 t=[r.randrange(d) for j in range(3)]
 b=[sum(x*y for x,y in zip(row,t))+(r.randrange(-2,3)*d) for row in a]; coeff=[r.randrange(-5,6) for _ in a]
 dep=tuple(sum(s*row[j] for s,row in zip(coeff,a)) for j in range(3));v=sum(z*y for z,y in zip(coeff,b));a=a+[dep]; b=b+[v]
 modular(a,b,d,0);modular(a,b[:-1]+[b[-1]+1],d,1)
modular([(0,0,0)], [0],1,0);modular([(0,0,0)],[1],2,1)
modular([(10**12+1,0,0)],[0],1,2);modular([(1,0,0)],[1],10**12+1,2)
def geom(A,ops,expect,record=None):
 inputs.extend([f'2 {len(ops)}',line(col(A))]+[line(col(rot)+tuple(t)) for rot,t in ops]);meta.append(('G',expect,A,ops,record))
def mul(a,b):return tuple(tuple(sum(x*y for x,y in zip(row,c)) for c in zip(*b)) for row in a)
def mv(a,v):return tuple(sum(x*y for x,y in zip(row,v)) for row in a)
def cent_basis(cc):
 n=len(cc); rr=sorted(product([-1,0,1],repeat=3),key=lambda row:(sum(abs(x) for x in row),row))
 allowed=[a for a in rr if any(a) and all(sum(x*y for x,y in zip(a,v))%1==0 for v in cc)]
 u=next((uu for uu in product(allowed,repeat=3) if g.determinant(uu)==n),None)
 assert u
 return tuple(tuple(int(12*x) for x in rr) for rr in g.inverse(u))
raw=json.loads((vf/'hall-catalogue.json').read_text(encoding='utf-8')); cat={v['number']:v for v in raw['space_groups']}
ids=(1,2,3,4,5,6,7,8,9,12,19,38,76,78,83,99,146,148,152,154,160,198,212,213,221,225)
for i in ids:
 rec=cat[i]; model,cc=h.load_model(rec,12); A=cent_basis(cc); ops={}
 origin=(3,-4,1)
 for rot,t in model:
  y=mv(rot,origin);shift=tuple(int(12*tt)+p-q for tt,p,q in zip(t,origin,y))
  ops.setdefault(rot,shift)
 geom(A,list(ops.items()),(0,i),rec)
two=((-1,0,0),(0,1,0),(0,0,-1));normal_ops=[(g.I,g.ZERO),(two,g.ZERO)]
# Unimodular shear U brings this R to Hall 3. R has a 4 although |U_ij| <= 2.
geom(g.I, [(g.I,g.ZERO), (((-1,4,0),(0,1,0),(0,0,-1)), g.ZERO)], (0,3), cat[3])
geom(((1,2049,0),(0,1,0),(0,0,1)), [(g.I,g.ZERO), (((-1,4098,0),(0,1,0),(0,0,-1)), g.ZERO)], (0,3), cat[3])
geom(((1,2,0),(0,1,0),(0,0,1)),normal_ops,(0,3))
geom(((1,3,0),(0,1,0),(0,0,1)),normal_ops,(2,0))
geom(((-1,0,0),(0,1,0),(0,0,1)),normal_ops,(1,0))
geom(((0,0,0),(0,1,0),(0,0,1)),normal_ops,(1,0))
geom(g.I,[(g.I,g.ZERO),(g.I,(1,0,0))],(1,0))
geom(((2,0,0),(0,1,0),(0,0,1)),[(g.I,g.ZERO),(((0,1,0),(1,0,0),(0,0,1)),g.ZERO)],(1,0))
geom(((1,0,0),(0,3,0),(0,0,1)),[(g.I,g.ZERO),(two,(0,1,0))],(2,0))
with tempfile.TemporaryDirectory(prefix='hall-review-') as td:
 tmp=Path(td); fc=os.environ.get('FC') or 'gfortran'
 files=['hall_catalog_data','iso_exact','irrep_catalog','phase_lattice','subgroups','setting_math','standard_identification']
 cc=subprocess.run([fc,'-O2','-fcheck=all','-ftrapv','-std=f2008','-J',td,'-I',td,*[src/(x+'.f90') for x in files],'-x','f95','-','-o',tmp/'harness'],input=driver,text=True,cwd=td,capture_output=True)
 if cc.returncode: print(cc.stderr); raise SystemExit(cc.returncode)
 proc=subprocess.run([tmp/'harness'],input='\n'.join(inputs)+'\n',capture_output=True,text=True,timeout=80,cwd=td)
 if proc.returncode:print(proc.stderr);raise SystemExit(proc.returncode)
 parsed=[list(map(int,l.split())) for l in proc.stdout.splitlines()];assert len(parsed)==len(meta),(len(parsed),len(meta))
 for item,expectation in zip(parsed,meta):
  typ=expectation[0]
  if typ=='S':
   _,exp,a,b,d=expectation;s,den,*o=item;assert s==exp,('modular',expectation,item)
   if s==0:assert den>0 and all((d*sum(x*y for x,y in zip(row,o))-den*y)%(d*den)==0 for row,y in zip(a,b))
  else:
   _,exp,a,ops,record=expectation;status,num,*data=item;assert (status,num)==exp,('group',exp,(status,num),a)
   if status==0 and record:
    model=h.load_model(record,12);bb=g.transpose([data[i:i+3] for i in range(0,9,3)]); o=tuple(F(x,data[-1]) for x in data[9:12]); st=g.StandardSetting(num,record['hall'],record['symbol'],record['hall_symbol'],record['choice'],bb,o)
    h.check_certificate(g.Subgroup('independent transformed Hall',g.Lattice(a),tuple(ops)),st,model)
 print('exact modular solved/unsatisfiable/cap arithmetic',sum(x[0]=='S' and x[1]==0 for x in meta),sum(x[0]=='S' and x[1]==1 for x in meta),sum(x[0]=='S' and x[1]==2 for x in meta))
 print('independent affine identifying controls',len(ids),'distinct IT types, including both enantiomorph pairs, centered and screw/glide settings; all certificates verified')
 print('geometry cases: shear 2 passes, shear 3 unresolved, invalid lattice/points rejected, incompatible screw unresolved')