#!/usr/bin/env python3
"""Pure standard-library verifier for the exact n=5 midpoint SOS certificate.
Run from any directory: python verify_certificate.py
No numerical solver, third-party library, network access, or cryptographic test.
"""
import itertools,json,math,time
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path

HERE=Path(__file__).resolve().parent
START=time.perf_counter()
def require(condition,message):
    if not condition:raise AssertionError(message)

def oriented(matrix):
    rows=[tuple(r) for r in matrix if any(r)]
    cols=[j for j in range(5) if any(r[j] for r in rows)]
    rows=[tuple(r[j] for j in cols) for r in rows]
    candidates=[]
    for order in itertools.permutations(range(len(rows))):
        columns=sorted((tuple(rows[i][j] for i in order) for j in range(len(cols))),reverse=True)
        candidates.append((len(rows),len(cols))+tuple(x for c in columns for x in c))
    return min(candidates)
@lru_cache(maxsize=None)
def canonical(edges):
    m=[[0]*5 for _ in range(5)]
    for e in edges:m[e//5][e%5]+=1
    base=min(oriented(m),oriented([list(r) for r in zip(*m)]))
    return REFERENCE[base] if len(edges)==6 else base
def decode(key):
    r,c=key[:2];d=key[2:];return tuple(5*i+j for j in range(c) for i in range(r) for _ in range(d[r*j+i]))
def rank_integer(rows):
    piv={}
    for data in rows:
        row=list(map(int,data))
        for p,b in sorted(piv.items()):
            if row[p]:
                a=row[p];v=b[p];row=[v*x-a*y for x,y in zip(row,b)];g=math.gcd(*row)
                if g>1:row=[x//g for x in row]
        p=next((i for i,v in enumerate(row) if v),None)
        if p is not None:
            if row[p]<0:row=[-v for v in row]
            piv[p]=row
    return len(piv)

bundle=json.loads((HERE/'certificate_data.json').read_text(encoding='utf-8'))
require(bundle['format']=='lih-wang5-midpoint-exact-sos-v1','Unexpected bundle format')
raw=bundle['stochastic_quotient'];model=bundle['coefficient_maps'];young=bundle['young_definitions_and_seeds'];certificate=bundle['rational_certificate']
KEYS=[tuple(x) for x in raw['orbit_keys']];POS={k:i for i,k in enumerate(KEYS)};P=raw['projection'];E=raw['ideal_matrix'];MAPS=model['maps'];META=model['metadata'];N=len(KEYS)
require(N==156 and len(P)==26,'Unexpected exact quotient size')
require(len(MAPS)==len(META)==66,'Expected66 Gram blocks')
require(len(POS)==N,'Duplicate raw monomial orbit keys')
REFERENCE={}
for saved_key in KEYS:
    edges=decode(saved_key);m=[[0]*5 for _ in range(5)]
    for e in edges:m[e//5][e%5]+=1
    independent_key=min(oriented(m),oriented([list(r) for r in zip(*m)]))
    require(independent_key not in REFERENCE,'Independent orbit classifier finds a collision')
    REFERENCE[independent_key]=saved_key
require(len(REFERENCE)==156,'Independent orbit count mismatch')

require(all(len(decode(k))==6 and canonical(tuple(sorted(decode(k))))==k for k in KEYS),'Raw orbit key is not canonical homogeneous degree six')

# Rebuild the exact midpoint polynomial directly from its120 permanent terms.
perms=list(itertools.permutations(range(5)));target5=Counter()
for a in itertools.product(range(5),repeat=5):
    total=sum(6**sum(x==y for x,y in zip(a,p)) for p in perms)
    value=1920+50000*int(len(set(a))==5)-total
    target5[canonical(tuple(5*i+a[i] for i in range(5)))]+=value
target6=Counter()
for key,v in target5.items():
    if v:
        edges=decode(key)
        for e in range(25):target6[canonical(tuple(sorted(edges+(e,))))]+=v
require(all(v==0 or k in POS for k,v in target6.items()),'Original target has a nonzero monomial orbit missing from quotient keys')
target_nonzero_orbit_count=sum(v!=0 for v in target6.values())
T=[target6.get(k,0) for k in KEYS]
require(T==raw['target_integer'] and raw['target_denominator']==500000,'Original midpoint target mismatch')
projected_target=[sum(a*b for a,b in zip(row,T)) for row in P]
require(projected_target==raw['projected_target_integer'],'Projected target mismatch')

# Rebuild315 symmetrized stochastic-ideal generators from their defining seeds.
relations={}
for seed in raw['marked_quintic_ideal_seeds']:
    terms=Counter()
    for j in range(5):
        terms[canonical(tuple(sorted(tuple(seed)+(j,))))]+=1
        terms[canonical(tuple(sorted(tuple(seed)+(5+j,))))]-=1
    vector=tuple(sorted((k,v) for k,v in terms.items() if v))
    if vector:
        if vector[0][1]<0:vector=tuple((k,-v) for k,v in vector)
        relations.setdefault(vector,None)
ideal_columns=[]
for v in relations:
    col=[0]*N
    for k,x in v:col[POS[k]]=x
    ideal_columns.append(col)
require(len(ideal_columns)==315,'Wrong ideal generator count')
require([list(x) for x in zip(*ideal_columns)]==E,'Stochastic ideal reconstruction mismatch')
require(all(sum(a*b for a,b in zip(row,col))==0 for row in P for col in ideal_columns),'Projection does not annihilate ideal')
rank_e=rank_integer(ideal_columns);rank_p=rank_integer(P)
require(rank_e==130 and rank_p==26,'Exact stochastic quotient ranks mismatch')

# Positive self-adjoint primitive Young operators, computed from the definition YY*.
def compose(a,b):return tuple(a[b[i]] for i in range(len(a)))
def perm_sign(p):return(-1)**sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p)))
@lru_cache(maxsize=None)
def young_positive(shape):
    n=sum(shape);rows=[];at=0
    for count in shape:rows.append(tuple(range(at,at+count)));at+=count
    cols=[tuple(r[j] for r in rows if len(r)>j) for j in range(max(shape))]
    def subgroup(blocks):
        result=[]
        for choices in itertools.product(*[list(itertools.permutations(b)) for b in blocks]):
            p=list(range(n))
            for b,q in zip(blocks,choices):
                for i,j in zip(b,q):p[i]=j
            result.append(tuple(p))
        return result
    rgroup=subgroup(rows);cgroup=subgroup(cols);Y=Counter()
    for r,c in itertools.product(rgroup,cgroup):Y[compose(r,c)]+=perm_sign(c)
    YY=Counter()
    for a,ca in Y.items():
        for b,cb in Y.items():YY[compose(a,tuple(b.index(i) for i in range(n)))]+=ca*cb
    YY={p:v for p,v in YY.items() if v};g=math.gcd(*YY.values());YY={p:v//g for p,v in YY.items()}
    require(g>0,'Nonpositive Young normalization')
    require(all(YY.get(tuple(p.index(i) for i in range(n)))==v for p,v in YY.items()),'Young operator not self-adjoint')
    square=Counter()
    for a,ca in YY.items():
        for b,cb in YY.items():square[compose(a,b)]+=ca*cb
    square={p:v for p,v in square.items() if v};first=next(iter(YY));kappa=F(square[first],YY[first])
    require(kappa>0 and all(square.get(p,0)==kappa*YY.get(p,0) for p in set(square)|set(YY)),'Young operator P^2=kappa P failed')
    # Positivity also follows directly from YY*/g, withg positive.
    return YY,kappa
OPS={};KAPPA={}
for name,info in young['operators'].items():
    group,kappa=young_positive(tuple(info['shape']));require(kappa==F(info['kappa']),'Young normalization mismatch');data=[]
    for p,v in group.items():
        rp=list(range(5));cp=list(range(5));labels=info['labels'];axis=info['axis']
        if axis in('row','both'):
            for i,j in enumerate(p):rp[labels[i]]=labels[j]
        if axis in('col','both'):
            for i,j in enumerate(p):cp[labels[i]]=labels[j]
        data.append((tuple(5*rp[e//5]+cp[e%5] for e in range(25)),v))
    OPS[name]=data;KAPPA[name]=kappa
COMMUTATION_INSTANCE_CHECKS=0
COMMUTATION_SUPPORT_PAIRS=0
HPOWER_CHECKS=0
@lru_cache(maxsize=None)
def check_commutation(first,second):
    global COMMUTATION_SUPPORT_PAIRS
    for a,ca in OPS[first]:
        for b,cb in OPS[second]:
            require(all(a[b[e]]==b[a[e]] for e in range(25)),'Projector factors do not commute on the matrix variables')
            COMMUTATION_SUPPORT_PAIRS+=1
    return True
@lru_cache(maxsize=None)
def orbit_apply(name,edges):
    q=Counter()
    for lut,v in OPS[name]:q[tuple(sorted(lut[e] for e in edges))]+=v
    return tuple((m,v) for m,v in q.items() if v)
def apply_projector(edges,ops):
    q={edges:1}
    for name in ops:
        new=Counter()
        for m,v in q.items():
            for mm,c in orbit_apply(name,m):new[mm]+=v*c
        q={m:v for m,v in new.items() if v}
    return q

# Centered invariant moments are expanded into the original A variables exactly.
@lru_cache(maxsize=None)
def colored_key(weight,edges):
    a=[[0]*5 for _ in range(5)]
    for e in weight:a[e//5][e%5]+=7
    for e in edges:a[e//5][e%5]+=1
    return min(oriented(a),oriented([list(r) for r in zip(*a)]))
def colored_decode(key):
    r,c=key[:2];d=key[2:];a=[];w=[]
    for j in range(c):
        for i in range(r):
            v=d[r*j+i];a.extend([5*i+j]*(v//7));w.extend([5*i+j]*(v%7))
    return tuple(a),tuple(w)
@lru_cache(maxsize=None)
def h_terms(n):
    out=[]
    for m in itertools.combinations_with_replacement(range(0,5),n):
        v=math.factorial(n)//math.prod(math.factorial(c) for c in Counter(m).values());out.append((m,v))
    return out
@lru_cache(maxsize=None)
def moment_key(key):
    a,w=colored_decode(key);n=len(w);initial_h=6-len(a)-n;terms=Counter()
    require(initial_h>=0,'Wrong homogeneous generator degree')
    for mask in range(1<<n):
        chosen=tuple(w[i] for i in range(n) if(mask>>i)&1);k=len(chosen);c=5**k*(-1)**(n-k)
        for h,v in h_terms(initial_h+n-k):terms[canonical(tuple(sorted(a+chosen+h)))]+=c*v
    ans=[0]*26
    for key,c in terms.items():
        col=POS[key]
        for i,row in enumerate(P):ans[i]+=row[col]*c
    return tuple(ans)
def moment(weight,edges):return moment_key(colored_key(tuple(sorted(weight)),tuple(sorted(edges))))

# Rebuild every coefficient map. The map is R(w*m_i*P*m_j)/(positive gcd).
# Sincew isH-invariant andP=P*, P^2=kappa P, it equals
# R(w*(P*m_i)*(P*m_j))/(kappa*positive gcd), a nonnegative PSD generator.
new_entries=0
for bi,b in enumerate(young['blocks']):
    require(bi<56 and b['dimension']==META[bi]['size'],'New block size mismatch');weight=tuple(b['weight']);ops=b['ops'];basis=b['basis'];div=META[bi]['normalizing_divisor'];require(div>0,'Nonpositive block scaling')
    require(len(weight)+2*b['degree']==6,'Wrong homogeneous weighted-square degree')
    for first,second in itertools.combinations(ops,2):
        check_commutation(*sorted((first,second)));COMMUTATION_INSTANCE_CHECKS+=1
    generator=bundle['positive_generators']['blocks'][bi];kappa=math.prod(KAPPA[name] for name in ops)
    require(F(generator['kappa'])==kappa and generator['g']==div and F(generator['positive_denominator'])==kappa*div and kappa>0,'Positive generator normalization mismatch')
    for name in ops:
        for lut,v in OPS[name]:require(tuple(sorted(lut[e] for e in weight))==tuple(sorted(weight)),'Weight is not fixed by projector subgroup')
    for x in basis:
        actual=apply_projector(tuple(x['seed']),ops);saved={tuple(m):v for m,v in x['projected']};require(actual==saved,'Young polynomial reconstruction mismatch')
        require(isinstance(x['hpower'],int) and x['hpower']>=0,'Negative or noninteger seed common-line-sum exponent');HPOWER_CHECKS+=1
        require(x['hpower']+len(x['seed'])==b['degree'],'Seed homogeneity failed')
    for i,x in enumerate(basis):
        for j in range(i,len(basis)):
            y=basis[j];fwd=[0]*26;reverse=[0]*26
            for m,c in y['projected']:
                q=moment(weight,tuple(sorted(tuple(x['seed'])+tuple(m))))
                for k,v in enumerate(q):fwd[k]+=c*v
            for m,c in x['projected']:
                q=moment(weight,tuple(sorted(tuple(y['seed'])+tuple(m))))
                for k,v in enumerate(q):reverse[k]+=c*v
            require(fwd==reverse,'Primitive Gram bilinear symmetry failed')
            require(all(MAPS[bi][k][i][j]*div==fwd[k] and MAPS[bi][k][j][i]*div==fwd[k] for k in range(26)),'Small PSD coefficient map mismatch');new_entries+=1
require(len(young['blocks'])==56,'Wrong Young block count')
linear_entries=0;linear_basis=[5*i+j for i in range(4) for j in range(4)]
for bi in range(56,66):
    weight=tuple(META[bi]['weight']);require(len(weight)==len(set(weight))==4,'Wrong quartic nonnegative weight')
    require(len(weight)+2*1==6,'Wrong homogeneous linear weighted-square degree')
    for i,a in enumerate(linear_basis):
        for j in range(i,len(linear_basis)):
            q=moment(weight,tuple(sorted((a,linear_basis[j]))))
            require(all(MAPS[bi][k][i][j]==q[k] and MAPS[bi][k][j][i]==q[k] for k in range(26)),'Linear PSD coefficient map mismatch');linear_entries+=1

# Exact rational matrices,26 exact coefficient equations,66 exact LDL tests.
require(certificate['target_projected_integer']==projected_target and certificate['target_denominator']==500000,'Certificate target mismatch')
locs=certificate['locations'];numer=certificate['base_upper_triangle_numerators'];require(len(locs)==len(numer)==1939,'Wrong rational variable count')
vals=[F(v,certificate['base_denominator']) for v in numer]
for change in certificate['corrections']:vals[change['column']]+=F(change['value'])
Q=[[[F(0) for _ in range(m['size'])] for _ in range(m['size'])] for m in META];lhs=[F(0)]*26;seen=set()
for loc,v in zip(locs,vals):
    bi,i,j=loc;require(0<=bi<66 and 0<=i<=j<META[bi]['size'] and tuple(loc)not in seen,'Invalid rational variable location');seen.add(tuple(loc));Q[bi][i][j]=Q[bi][j][i]=v
    for k in range(26):lhs[k]+=MAPS[bi][k][i][j]*v*(1 if i==j else 2)
require(all(v==F(t,500000) for v,t in zip(lhs,projected_target)),'Exact polynomial coefficient identity failed')
pivots=0;minimum=None
for bi,matrix in enumerate(Q):
    n=len(matrix)
    for k in range(n):
        p=matrix[k][k];require(p>0,f'Block{bi} has nonpositive exact LDL pivot{k}');pivots+=1;minimum=p if minimum is None or p<minimum else minimum
        for i in range(k+1,n):
            for j in range(i,n):matrix[i][j]-=matrix[i][k]*matrix[j][k]/p;matrix[j][i]=matrix[i][j]
result={'independent_full_row_permutation_canonicalizer':True,'h_expanded_from_first_row':True,'all_exact':True,'verified':True,'raw_canonical_degree_six_orbits_checked':N,'original_target_nonzero_orbits_covered':target_nonzero_orbit_count,'projector_factor_commutation_instances':COMMUTATION_INSTANCE_CHECKS,'distinct_projector_factor_pairs_checked':check_commutation.cache_info().currsize,'commuting_support_permutation_pairs_checked':COMMUTATION_SUPPORT_PAIRS,'homogeneous_weighted_square_degrees_checked':66,'nonnegative_seed_hpower_checks':HPOWER_CHECKS,'original_permanent_assignments':3125,'original_permanent_terms':120,'stochastic_ideal_generators':315,'exact_ideal_rank':rank_e,'exact_quotient_rank':rank_p,'young_operators_verified_from_YYstar':len(OPS),'new_gram_entries_rebuilt_both_directions':new_entries,'linear_gram_entries_rebuilt':linear_entries,'projected_coefficients_per_entry':26,'rational_coefficient_equations':26,'positive_definite_gram_blocks':66,'positive_exact_ldl_pivots':pivots,'minimum_pivot_approximate_display_only':float(minimum),'elapsed_seconds':time.perf_counter()-START,'conclusion':'Exact nonnegative degree-six representation of h times the order-five midpoint chord gap on the homogeneous stochastic variety. With common line sumh=1, the midpoint Lih-Wang inequality follows.','dependencies':'Python standard library only','cryptographic_checks':False}
print(json.dumps(result,ensure_ascii=False,indent=2))
