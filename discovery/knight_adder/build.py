from pathlib import Path
root=Path(__file__).resolve().parent
t=(root/'calculator.template').read_text(encoding='utf8')
engine=(root/'engine.js').read_text(encoding='utf8')
assert t.count('__ENGINE__')==1
(root.parent/'Knight-Calculator.html').write_text(t.replace('__ENGINE__',engine),encoding='utf8',newline='\n')
