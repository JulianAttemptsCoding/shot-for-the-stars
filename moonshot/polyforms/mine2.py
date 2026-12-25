"""Full text of chosen pages, plus counts of open-case wording and finder names over the whole site."""
import sys,os,re,html,collections
d=sys.argv[1]; P={}
for l in open(os.path.join(d,'_urls.txt'),encoding='utf-8'):
    fn,u=l.rstrip('\n').split('\t'); t=open(fn,encoding='utf-8',errors='replace').read()
    x=re.sub(r'<(script|style)\b.*?</\1>','',t,flags=re.S|re.I)
    x=re.sub(r'<img[^>]*alt="([^"]*)"[^>]*>',r' [\1] ',x,flags=re.I)
    x=re.sub(r'\s+',' ',html.unescape(re.sub(r'<[^>]+>',' ',x)))
    P[u.replace('https://sicherman.net/','')]=(x,fn)
def lm(fn):
    f=fn+'.lm'; return open(f).read()[5:16] if os.path.exists(f) else '?'
mode=sys.argv[2]
if mode=='text':
    n=int(sys.argv[3])
    for k in sys.argv[4:]:
        x,fn=P[k]; print(f'=== {k} [{lm(fn)}] {len(x)}\n{x[:n]}')
elif mode=='phr':
    pats=[r'if you (find|know|can|have)[^.]{0,120}\.',r'please (write|send|e-?mail|let me)[^.]{0,80}\.',r'\b(AI|LLM|ChatGPT|Claude|Gemini|artificial intelligence)\b',
          r'(not known|unknown|unsolved|no solution (is )?known|may not be minimal|not (been )?prove[nd]|have no known)[^.]{0,80}\.',r'\b(smaller|improved|better)\b[^.]{0,60}\b20(25|26)\b[^.]{0,40}\.',r'\bIn (January|February|March|April|May|June|July|August|September|October|November|December),? 2026[^.]{0,100}\.']
    for p in pats:
        c=collections.Counter(); ex={}
        for k,(x,fn) in P.items():
            for m in re.finditer(p,x):
                s=m.group(0)[:150]; c[s]+=1; ex.setdefault(s,[]).append(k)
        print('\n##',p[:60],'distinct',len(c),'pages',len({k for v in ex.values() for k in v}))
        for s,n in c.most_common(14): print(n,'|',s,'|',ex[s][:4])
    names=collections.Counter()
    for k,(x,fn) in P.items():
        if '2026' in lm(fn):
            for m in set(re.findall(r'\b(?:by|and|from|thanks to|to)? ?((?:[A-Z][a-z]+ )(?:[A-Z]\. )?[A-Z][a-z]+) (?:found|improved|discovered|has found|proved|reports|sent|supplied|contributed)',x)): names[m]+=1
    print('\n## finders on pages changed in 2026',names.most_common(25))
