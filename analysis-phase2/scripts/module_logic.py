#!/usr/bin/env python3
"""Evaluate frozen KEGG expressions; spaces=steps, comma=alternatives,
+=required complex components, -=optional component/group. Missing profiles
produce lower/upper bounds, not an assumed gene absence. Step fractions refer
to explicit outer sequential steps; an unsplit complex is one step.
"""
import re

def split_top(s, separators):
    depth=0; start=0; out=[]
    for i,c in enumerate(s):
        if c=='(': depth+=1
        elif c==')':
            depth-=1
            if depth<0: raise ValueError(s)
        elif depth==0 and c in separators:
            out.append(s[start:i].strip()); start=i+1
    if depth: raise ValueError(s)
    out.append(s[start:].strip())
    return [x for x in out if x]

def parse(s):
    s=' '.join(s.split())
    if '--' in s: raise ValueError('Unspecified KEGG steps are unsupported')
    if not s: raise ValueError('Empty expression')
    # Spaces bind less tightly than alternatives, then complexes.
    for sep,op in [(' ','and'),(',','or')]:
        parts=split_top(s,sep)
        if len(parts)>1:return (op,tuple(parse(x) for x in parts))
    depth=0; start=0; terms=[]; optional=False
    for i,c in enumerate(s):
        if c=='(':depth+=1
        elif c==')':depth-=1
        elif depth==0 and c in '+-':
            if i>start:terms.append(('optional' if optional else 'required',s[start:i]))
            optional=c=='-';start=i+1
    if terms or start:
        terms.append(('optional' if optional else 'required',s[start:]))
        return ('and',tuple(parse(x) for kind,x in terms if kind=='required'))
    if s.startswith('(') and s.endswith(')'):return parse(s[1:-1])
    if re.fullmatch('[KM][0-9]{5}',s):return ('leaf',s)
    raise ValueError('Unsupported expression '+s)

def evaluate(node,present,definitions,unknown=frozenset(),stack=()):
    op,x=node
    if op=='leaf':
        if x.startswith('M'):
            if x in stack:raise ValueError('Cyclic modules')
            return evaluate(parse(definitions[x]['definition']),present,definitions,unknown,stack+(x,))
        return x in present, x in present or x in unknown
    children=[evaluate(n,present,definitions,unknown,stack) for n in x]
    fun=all if op=='and' else any
    return tuple(fun(v[i] for v in children) for i in (0,1))

def summarize(expression,present,definitions,unknown=frozenset()):
    expression=' '.join(expression.split())
    steps=split_top(expression,' ')
    bounds=[evaluate(parse(s),present,definitions,unknown) for s in steps]
    return dict(steps=len(steps),complete_lower=all(x[0] for x in bounds),
                complete_upper=all(x[1] for x in bounds),
                fraction_lower=sum(x[0] for x in bounds)/len(steps),
                fraction_upper=sum(x[1] for x in bounds)/len(steps),
                step_lower=''.join(str(int(x[0])) for x in bounds),
                step_upper=''.join(str(int(x[1])) for x in bounds))

def selftest():
    def ev(s,p,u=()):return evaluate(parse(s),set(p.split()),{},set(u))
    assert ev('K00001+K00002-K00003','K00001 K00002')==(True,True)
    assert ev('K00001+K00002-K00003+K00004','K00001 K00002')==(False,False)
    assert ev('K00001-(K00002,K00003)+K00004','K00001 K00004')==(True,True)
    assert ev('(K00001 K00002),K00003','K00003')==(True,True)
    assert ev('K00001,K00002 K00003','K00001')==(False,False)
    assert ev('K00001,K00002 K00003','K00002 K00003')==(True,True)
    assert ev('K00001+K00002','K00001',['K00002'])==(False,True)
    assert ev('K00001,K00002','K00001',['K00002'])==(True,True)
    d={'M00001':{'definition':'K00001 K00002'}}
    assert evaluate(parse('M00001 K00003'),{'K00001','K00002','K00003'},d)==(True,True)
    assert summarize('K00001 (K00002,K00003)',{'K00001'},{})['fraction_lower']==.5
    assert ev('K00001\nK00002','K00001 K00002')==(True,True)
    try: parse('--')
    except ValueError: pass
    else: raise AssertionError('Unspecified step accepted')
    print('12 module-logic checks passed')
if __name__=='__main__':selftest()
