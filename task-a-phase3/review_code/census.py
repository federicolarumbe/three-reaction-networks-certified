import itertools
C=[(a,b,c) for a in range(3) for b in range(3) for c in range(3) if a+b+c<=2]
assert len(C)==10
def canon(t): return min(tuple(sorted(tuple(y[p] for p in perm) for y in t)) for perm in itertools.permutations(range(3)))
cls=sorted({canon(t) for t in itertools.combinations_with_replacement(C,3)})
if __name__=="__main__": print("classes",len(cls))
# also: sources collinear / repeated? report
surv=[]
for c in cls:
    L2=any(all(y[i]==0 for y in c) for i in range(3))
    L1=any(all(y[i]>0 for y in c) for i in range(3))
    mixed=any({y[i] for y in c if y[i]>0}=={1,2} for i in range(3))
    if not(L1 or L2) and mixed: surv.append(c)
nm=lambda y:'+'.join(f"{'' if k==1 else k}{s}" for k,s in zip(y,'XYZ') if k) or '0'
if __name__=="__main__":
  for c in surv: print([nm(y) for y in c])
