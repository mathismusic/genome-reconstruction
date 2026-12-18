import re,sys,datetime
pat=re.compile(r'^\[(\d{4}-\d\d-\d\d \d\d:\d\d:\d\d)\] (?:root: )?INFO: (.+)$')
for log in sys.argv[1:]:
    inside=False; ev=[]
    for line in open(log,errors='replace'):
        m=pat.match(line)
        if not m: continue
        t=datetime.datetime.strptime(m.group(1),'%Y-%m-%d %H:%M:%S'); msg=m.group(2)
        if msg.startswith('>>>STAGE: assembly'): inside=True; continue
        if msg.startswith('>>>STAGE: consensus'):
            ev.append((t,'<end>')); break
        if inside: ev.append((t,msg))
    print('==',log.replace('/flye.log','').replace('./',''))
    for i in range(len(ev)-1):
        d=int((ev[i+1][0]-ev[i][0]).total_seconds())
        if ev[i][1].startswith(('Overlap-based','Median')): continue
        print(f"   {d:>6}s  {ev[i][1][:60]}")
    print()
