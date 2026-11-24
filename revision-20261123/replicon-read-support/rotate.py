import sys
fa,name,r,out=sys.argv[1],sys.argv[2],int(sys.argv[3]),sys.argv[4]
seqs={};order=[];cur=None
for l in open(fa):
    if l.startswith('>'):
        cur=l[1:].split()[0];order.append(cur);seqs[cur]=[]
    else: seqs[cur].append(l.strip())
with open(out,'w') as o:
    for n in order:
        s=''.join(seqs[n])
        if n==name: s=s[len(s)-r:]+s[:len(s)-r]
        o.write('>%s\n'%n)
        for i in range(0,len(s),80): o.write(s[i:i+80]+'\n')
