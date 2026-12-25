"""Literature sweep: which dwarf searches cover which hosts. Queries the arXiv API (3 s between calls), saves id, date, authors, title, abstract."""
import requests,time,re,sys,csv,pathlib
import xml.etree.ElementTree as E
OUT=pathlib.Path('.moonshot-local/dwarfs/arxiv.csv')
Q=['abs:"dwarf galaxies" AND abs:"Legacy Surveys"','abs:"dwarf satellites" AND abs:"Legacy"','au:Karachentsev AND abs:dwarf','au:Karachentseva AND abs:dwarf','au:Donatiello','au:Martinez-Delgado AND abs:dwarf',
'au:Carlsten AND abs:dwarf','au:Crosby AND abs:dwarf','au:Mueller AND abs:"dwarf galaxies" AND abs:survey','ti:ELVES','abs:"ELVES-Field"','abs:MATLAS AND abs:dwarf','abs:SMUDGes','abs:"ultra-diffuse galaxies" AND abs:"Legacy"',
'au:Tanoglidis','au:Paudel AND abs:dwarf','abs:"low surface brightness" AND abs:"Dark Energy Survey" AND abs:galaxies','abs:"satellite" AND abs:"SAGA survey"','abs:"dwarf" AND abs:Euclid AND abs:"low surface brightness"','abs:"dwarf galaxies" AND abs:Rubin AND abs:discovery',
'abs:"dwarf galaxy candidates"','abs:"new dwarf" AND abs:galaxy AND abs:discovery','abs:"dwarf companions" AND abs:nearby','abs:"DELVE" AND abs:dwarf','abs:"DR11" AND abs:"Legacy Surveys"','abs:"dwarf" AND abs:"NGC 253"','abs:"dwarf" AND abs:"Centaurus group"','abs:"dwarf" AND abs:"Sculptor group"',
'abs:"satellite system" AND abs:dwarf AND abs:"Hyper Suprime-Cam"','abs:"partially resolved" AND abs:dwarf','abs:"semi-resolved" AND abs:dwarf','abs:"isolated dwarf" AND abs:nearby AND abs:"HST"','abs:"Local Volume" AND abs:"new dwarf"','abs:"visual inspection" AND abs:"dwarf" AND abs:"Legacy"',
'abs:"low surface brightness galaxies" AND abs:"deep learning"','abs:"dwarf galaxies" AND abs:"machine learning" AND abs:imaging','abs:"amateur" AND abs:dwarf AND abs:galaxy','abs:"DGSAT"','abs:"dwarf satellites" AND abs:DECam','abs:"satellite galaxies" AND abs:"M83"','abs:"dwarf" AND abs:"NGC 1313"','abs:"dwarf" AND abs:"Zone of Avoidance"','abs:"FASHI"','abs:"WALLABY" AND abs:dwarf','abs:"DESI" AND abs:"dwarf galaxies" AND abs:catalog','abs:"dwarf" AND abs:"NGC 55"','abs:"dwarf" AND abs:"NGC 2403"','abs:"dwarf" AND abs:"NGC 300"','abs:"faint satellites" AND abs:"Magellanic analog"','abs:"dwarf" AND abs:"NGC 4631"','abs:"dwarf" AND abs:"NGC 1291"','abs:"dwarf" AND abs:"Dorado group"','abs:"dwarf" AND abs:"NGC 3115"','abs:"dwarf" AND abs:"Circinus"','abs:"dwarf" AND abs:"NGC 5128"','abs:"dwarf" AND abs:"Eridanus"','abs:"dwarf" AND abs:"Leo group"','abs:"dwarf" AND abs:"Canes Venatici"']
N={'a':'http://www.w3.org/2005/Atom'}; R={}
if OUT.exists():
    for r in csv.DictReader(open(OUT,encoding='utf8')): R[r['id']]=r
def q(s,start=0,n=100):
    for k in range(5):
        try:
            x=requests.get('https://export.arxiv.org/api/query',params=dict(search_query=s,sortBy='submittedDate',sortOrder='descending',start=start,max_results=n),timeout=60)
            if x.status_code==200: return x.text
        except requests.RequestException: pass
        time.sleep(6*(k+1))
    return ''
for s in (sys.argv[1:] or Q):
    t=q(s); time.sleep(3)
    if not t: print('FAILED',s); continue
    es=E.fromstring(t).findall('a:entry',N); new=0
    for e in es:
        i=e.find('a:id',N).text.split('/abs/')[-1]; i=re.sub(r'v\d+$','',i)
        if i not in R: new+=1
        R[i]=dict(id=i,date=e.find('a:published',N).text[:10],authors='; '.join(a.find('a:name',N).text for a in e.findall('a:author',N)[:6]),title=re.sub(r'\s+',' ',e.find('a:title',N).text),abstract=re.sub(r'\s+',' ',e.find('a:summary',N).text))
    print(f'{len(es):4d} {new:4d} new  {s}',flush=True)
    with open(OUT,'w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,['id','date','authors','title','abstract']); w.writeheader(); w.writerows(sorted(R.values(),key=lambda r:r['date'],reverse=True))
print(len(R),'papers')
