"""Optional portable report builder. Requires the Python Markdown package."""
import base64
import io
from pathlib import Path
import re
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

import markdown

ROOT = Path(__file__).resolve().parent


def encode(data):
    return base64.b64encode(data).decode('ascii')


def main():
    note = (ROOT/'README.md').read_text(encoding='utf8')
    body = markdown.markdown(note,extensions=['tables','fenced_code'])
    cover = (ROOT/'alias48.png').read_bytes()
    body = body.replace('src="alias48.png"', 'src="data:image/png;base64,'+encode(cover)+'"')
    body = re.sub(r'<a href="(?!https:)[^"]+">([^<]+)</a>',r'<a href="#files">\1</a>',body)
    bundle = io.BytesIO()
    with ZipFile(bundle,'w') as z:
        files = [ROOT.parents[1]/'requirements.txt'] + sorted(
            p for p in ROOT.iterdir() if p.suffix in {'.md','.csv','.py','.png','.adql'})
        for path in files:
            name = path.relative_to(ROOT.parents[1]).as_posix()
            z.writestr(ZipInfo(name),path.read_bytes(),compress_type=ZIP_DEFLATED)
    header = """<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>48 orbits in one Gaia eclipse cycle | Julian</title>
<style>
*{box-sizing:border-box}body{margin:0;color:#172e45;background:#f5f7f9;font:17px/1.62 system-ui,sans-serif}
main{margin:auto;max-width:930px;background:white;padding:clamp(20px,6vw,64px)}
h1,h2{line-height:1.13;letter-spacing:-.03em;text-wrap:balance}
h1{font-size:clamp(32px,5vw,53px);margin:0 0 18px}h1+p{color:#007875}
h2{margin-top:2em}a{color:#006f70;text-underline-offset:3px}
img{width:100%;height:auto}li+li{margin-top:1em}table{border-collapse:collapse;width:100%}
th,td{text-align:left;border-bottom:1px solid #d5e0e5;padding:.5em;font-variant-numeric:tabular-nums}
pre{padding:1em;background:#edf3f5;overflow:auto}footer{padding:1em;background:#142d47;color:white}
footer a{color:white;font-weight:700}footer p{margin:6px 0;font-size:.88rem}
@media print{body{font-size:11pt}main{padding:0}h2{break-after:avoid}table,img{break-inside:avoid}footer{display:none}}
</style><main>"""
    footer = f"""<footer id="files"><a download="Julian-TIC-170081245.zip"
href="data:application/zip;base64,{encode(bundle.getvalue())}">Download the complete analysis (.zip)</a>
<p>Includes the note, figure, data tables, code and tests. Raw archive files download separately through fetch.py.</p></footer></main></html>"""
    (ROOT/'Julian-TIC-170081245.html').write_text(header+body+footer,encoding='utf8',newline='\n')


if __name__=='__main__':
    main()
