"""Gaia DR4 epoch RV extraction via HTTP range reads of ESA Parquet files."""
import io
import requests
import pyarrow.parquet as pq
import pyarrow.compute as pc
import pyarrow as pa
from pathlib import Path

BASE = "https://cdn.gea.esac.esa.int/Gaia/gdr4/Spectroscopy/RvsEpochParametersSingle/"
targets = [266583779637681024,266583779637681408,3033874742246494848,3033874742246495744]
fields = "source_id transit_id rv_validity_flag rv_invalid_reason radial_velocity radial_velocity_error radial_velocity_status obs_time_rv rv_outlier_probability outlier_status expected_sig_to_noise".split()

class Remote(io.RawIOBase):
    def __init__(self,url,size):
        self.url, self.size, self.pos = url, size, 0
        self.session = requests.Session()
    def readable(self): return True
    def seekable(self): return True
    def tell(self): return self.pos
    def seek(self,n,whence=0):
        self.pos = [0,self.pos,self.size][whence]+n
        return self.pos
    def read(self,n=-1):
        stop = self.size if n<0 else min(self.size,self.pos+n)
        if stop<=self.pos: return b""
        key=f"bytes={self.pos}-{stop-1}"
        r=self.session.get(self.url,headers={"Range":key},timeout=65,stream=True)
        assert r.status_code==206 and r.headers["Content-Range"]==key.replace("="," ")+f"/{self.size}"
        data=r.content
        assert len(data)==stop-self.pos
        self.pos=stop
        return data
    def close(self):
        self.session.close()
        super().close()

def region(s):
    return f"{s>>59:X}"+"".join(str(s>>j&3) for j in range(57,34,-2))

def fetch():
    manifest=requests.get(BASE+"_data_file_sizes.txt",timeout=20)
    manifest.raise_for_status()
    for line in manifest.text.splitlines():
        name,size=line.split()
        if not any(region(i).startswith(name.split("=")[1].split("/")[0]) for i in targets):continue
        cache=Path("cache")/(name.split("/")[-1])
        if cache.exists():
            yield pq.ParquetFile(cache).read()
            continue
        with Remote(BASE+name[2:],int(size)) as f:
            p=pq.ParquetFile(f)
            pieces=[]
            for j in range(p.num_row_groups):
                stats=p.metadata.row_group(j).column(p.schema.names.index("source_id")).statistics
                if not any(stats.min<=i<=stats.max for i in targets):continue
                print(name,j,flush=True)
                tab=p.read_row_group(j,columns=fields,use_threads=False)
                pieces.append(tab.filter(pc.is_in(tab["source_id"],value_set=pa.array(targets))))
            if pieces:
                result=pa.concat_tables(pieces)
                pq.write_table(result,cache)
                yield result

if __name__=="__main__":
    tab=pa.concat_tables(list(fetch()))
    assert set(tab["source_id"].to_pylist())==set(targets)
    assert len(set(zip(tab["source_id"].to_pylist(),tab["transit_id"].to_pylist())))==len(tab)
    tab.to_pandas().sort_values(["source_id","obs_time_rv"]).to_csv("epoch_rv.csv",index=False)
    print(len(tab))

