from pathlib import Path
import shutil
from groups import dir
data=Path('../auriga/data')
for file in ('ucc.csv','hunt24.csv','hit79793.csv'):
    shutil.copyfile(data/file,dir/file)
