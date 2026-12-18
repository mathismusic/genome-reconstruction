import re, sys, datetime, glob, os
pat = re.compile(r'^\[(\d{4}-\d\d-\d\d \d\d:\d\d:\d\d)\] root: INFO: >>>STAGE: (\w+)')
end = re.compile(r'^\[(\d{4}-\d\d-\d\d \d\d:\d\d:\d\d)\]')
rows=[]
for log in sys.argv[1:]:
    marks=[]; last=None
    for line in open(log, errors='replace'):
        m=pat.match(line)
        if m:
            marks.append((datetime.datetime.strptime(m.group(1),'%Y-%m-%d %H:%M:%S'), m.group(2)))
        e=end.match(line)
        if e: last=datetime.datetime.strptime(e.group(1),'%Y-%m-%d %H:%M:%S')
    stages={}
    for i,(t,name) in enumerate(marks):
        nxt = marks[i+1][0] if i+1<len(marks) else last
        stages[name]=stages.get(name,0)+int((nxt-t).total_seconds())
    total=int((last-marks[0][0]).total_seconds())
    rows.append((log, total, stages))
names=['configure','assembly','consensus','repeat','contigger','polishing','finalize']
hdr=f"{'run':<42}{'total':>7}" + ''.join(f"{n[:9]:>10}" for n in names)
print(hdr); print('-'*len(hdr))
for log,total,st in rows:
    label=log.replace('/flye.log','').replace('./','')
    line=f"{label:<42}{total:>7}"
    for n in names:
        v=st.get(n,0)
        line+=f"{v:>8}  " if v else f"{'-':>8}  "
    print(line)
print()
print("fraction of total:")
print(hdr); print('-'*len(hdr))
for log,total,st in rows:
    label=log.replace('/flye.log','').replace('./','')
    line=f"{label:<42}{total:>7}"
    for n in names:
        v=st.get(n,0)
        line+=f"{100*v/total:>7.1f}%  "
    print(line)
