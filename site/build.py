"""Build the self-contained public page from the three SHA-pinned profiles.
Run python3 -IBS site/build.py NEW_OUTPUT_DIRECTORY from the project root.
The optional --video argument is a public YouTube ID. No network access.
"""
from pathlib import Path
from hashlib import sha256
import argparse,json,re,sys
from fractions import Fraction
root=Path(__file__).resolve().parent.parent
base=root/'site'
args=argparse.ArgumentParser()
args.add_argument('out',type=Path)
args.add_argument('--video',default='')
opt=args.parse_args()
ids=['straight_1e4','straight_2e4','curved_1e4']
pins=['879031b27b40a949e1c7edf3712192881cacb9876ef69d43cbbc6238c6897c75','bd54d0ebe56303282dfa796954db01bcbb619d8776545040e3a4ae8aa62af073','413410a466908e92c65794619d440c24138ba286e721554d1d9cdc9a639c02de']
cases=[]
for i,key in enumerate(ids):
    raw=(root/'public_kit'/'scratch'/('witness_'+key+'.txt')).read_bytes()
    if sha256(raw).hexdigest()!=pins[i]:sys.exit('Unexpected profile '+key)
    rows=raw.decode('ascii').splitlines()
    n=[12,12,30][i]
    if rows[1]!='ETA_COUNT '+str(n) or not rows[2+n].startswith('HP_COUNT '):sys.exit('Unexpected mode count')
    modes=[]
    for row in rows[2:2+n]:
        m,k,q=row.split()
        if not Fraction(q):sys.exit('Empty frequency')
        modes.append([int(m),int(k),q])
    cases.append(dict(key=key,name=['Cylinder A','Cylinder B','Toroidal shell'][i],
        setup=['A straight, periodic cylinder with wall amplitude 0.0001.','A straight, periodic cylinder with wall amplitude 0.0002, twice the amplitude in A.','A weakly curved shell with wall amplitude 0.0001, aspect ratio 10,000 and 5,000 field periods.'][i],
        r=['2e-11','7.5e-10','7e-10'][i],c='0.043066' if i==2 else '0.040558',error=['2.69e-10','1.01e-8','8.85e-9'][i],modes=modes,sha256=pins[i],torus=i==2,
        claim=[64800,3440,11000][i],lower=['0.00001743431788','0.00003484040104','0.00009880045883'][i]))
watch=''
if opt.video:
    if not re.fullmatch(r'[\w-]{11}',opt.video,flags=re.ASCII):sys.exit('Invalid video ID')
    watch='<a href="https://youtu.be/'+opt.video+'" id="watch"><img style="width:100%;border-radius:8px" width="1280" height="720" src="media/tutorial.png" alt="Watch the narrated tutorial on YouTube" class="poster"></a><p><a href="https://youtu.be/'+opt.video+'">Watch on YouTube</a> · <a href="tutorial/transcript.html">Read the transcript</a></p>'
template=(base/'index.template').read_text()
for marker,value in [('@@VIDEO@@','<a href="https://youtu.be/'+opt.video+'">Video</a>' if opt.video else ''),('@@WATCH@@',watch),('@@CSS@@',(base/'styles.css').read_text()),('@@JS@@',(base/'demo.js').read_text()),('@@CASES@@',json.dumps(cases,ensure_ascii=False))]:
    if template.count(marker)!=1:sys.exit(marker)
    template=template.replace(marker,value.strip())
opt.out.mkdir(exist_ok=False)
(opt.out/'index.html').write_text(template)
(opt.out/'START_HERE.html').write_text(template)
(opt.out/'profiles.json').write_text(json.dumps(cases,indent=2,ensure_ascii=False)+'\n')
print(sha256(template.encode()).hexdigest())
