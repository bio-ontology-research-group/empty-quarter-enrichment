import sys
paf,name,r=sys.argv[1],sys.argv[2],int(sys.argv[3])
iv=[];L=None
for l in open(paf):
    c=l.rstrip('\n').split('\t')
    if c[5]!=name or int(c[11])<20 or 'tp:A:P' not in c[12:]: continue
    L=int(c[6]); iv.append((int(c[7]),int(c[8]),c[0],int(c[1])))
def spanning(a,b): return sum(1 for s,e,_,_ in iv if s<=a and e>=b)
def mindepth(a,b,step=100): return min(spanning(p,p+1) for p in range(a,b,step))
print('measure\tvalue')
print('replicon_length\t%d'%L)
print('reads_mapq20_primary\t%d'%len(iv))
print('mean_depth\t%.2f'%(sum(e-s for s,e,_,_ in iv)/L))
print('min_depth_whole_replicon_100bp_steps\t%d'%mindepth(0,L))
print('reads_spanning_circular_junction_pm500bp\t%d'%spanning(r-500,r+500))
print('reads_spanning_circular_junction_pm2kb\t%d'%spanning(r-2000,r+2000))
# original coordinates of the solute region: kdpF start to ectA end taken from Table S41 window 84,000-137,000
a,b=84000+r,137000+r
print('min_depth_kdp_to_ect_interval\t%d'%mindepth(a,b))
print('min_reads_spanning_any_5kb_window_in_interval\t%d'%min(spanning(p,p+5000) for p in range(a,b-5000+1,500)))
print('min_reads_spanning_any_10kb_window_in_interval\t%d'%min(spanning(p,p+10000) for p in range(a,b-10000+1,500)))
longest=max((e-s for s,e,_,_ in iv if e>a and s<b),default=0)
print('longest_alignment_overlapping_interval\t%d'%longest)
print('reads_spanning_whole_interval\t%d'%spanning(a,b))
print('longest_alignment_spanning_whole_interval\t%d'%max((e-s for s,e,_,_ in iv if s<=a and e>=b),default=0))
