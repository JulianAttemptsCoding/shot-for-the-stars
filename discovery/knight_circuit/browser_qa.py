"""Optional browser QA of the offline lab. Requires local Playwright and Chromium."""
import base64, re
from pathlib import Path
from playwright.sync_api import sync_playwright

def check(raw,frames):
    bits=bin(int.from_bytes(base64.b64decode(raw.split('MAP')[1].split()[0]+'=='),'big'))[2:].zfill(512)
    body=''.join(line for line in raw.splitlines() if line and line[0] not in ('#','x'))
    x=y=0
    live=set()
    for n,ch in re.findall(r'(\d*)([ob$])',body):
        n=int(n or 1)
        if ch=='$':
            x=0
            y+=n
        else:
            if ch=='o':
                live.update((x+i,y) for i in range(n))
            x+=n
    offsets=[(i,j) for j in (-1,0,1) for i in (-1,0,1)]
    for t,frame in enumerate(frames):
        assert len(live)==len(frame) and live==set(map(tuple,frame)),t
        if t==len(frames)-1:
            break
        window={(x+i,y+j) for x,y in live for i,j in offsets}
        next_live=set()
        for x,y in window:
            k=0
            for i,j in offsets:
                k=k*2+((x+i,y+j) in live)
            if bits[k]=='1':
                next_live.add((x,y))
        live=next_live

def main():
    errors=[]
    with sync_playwright() as pw:
        b=pw.chromium.launch(headless=True)
        p=b.new_page(viewport={'width':1280,'height':850})
        p.on("pageerror",lambda e:errors.append(str(e)))
        p.goto((Path(__file__).resolve().parent.parent/'Knight-Lab.html').as_uri())
        entries=p.evaluate("Object.keys(data)")
        assert len(entries)==40
        total=0
        for key in entries:
            raw,frames=p.evaluate("""key=>{
              let m=key.match(/^(in|and|nand)-([01]+)$/);
              let val=m?m[1]:key;
              let n=menus.findIndex(l=>l.some(a=>a[0]===val));
              choose(n);kind=val;if(m)bits=m[2];loadCase(0);
              if(id!==key)throw Error('case mismatch');
              return [data[id],frames.map(f=>f.map(xy))]
            }""",key)
            check(raw,frames)
            total+=len(frames)
        for width in [390,768,1280]:
            p.set_viewport_size({'width':width,'height':850})
            for n in [0,1,2,3,4]:
                p.locator('#tabs button').nth(n).click()
                p.locator('#marks button').last.click()
                if n in (1,2):
                    before=p.locator('#truth').inner_text()
                    p.locator('#bits button').first.click()
                    after=p.locator('#truth').inner_text()
                    assert 'Measured' in before and before!=after
                assert p.evaluate("document.documentElement.scrollWidth<=innerWidth")
        p.locator('#reset').click()
        p.locator('#next').click()
        assert p.evaluate("time===1")
        p.locator('#play').click()
        p.wait_for_function("time>2",timeout=3000)
        p.locator('#play').click()
        assert not errors,errors
        print('PASS',len(entries),'RLEs,',total,'whole frames, three viewport widths and controls')
        b.close()
if __name__=='__main__':
    main()
