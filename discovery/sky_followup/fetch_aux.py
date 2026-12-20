"""Optional network re-fetch of public spectroscopy, cutouts and broadband colors."""
import sys, requests, pyarrow as pa, pyarrow.parquet as pq, pyarrow.compute as pc
import pandas as pd
from sources import raw,here,sample,cone,get,gaia
sys.path.insert(0,str(here.parents[1]/'doubles'))
from fetch_epoch import Remote,region

def epochs(i):
    sid=int(sample.iloc[i].source_id)
    out=raw/f'rv{i}.csv'
    if out.exists(): return
    base="https://cdn.gea.esac.esa.int/Gaia/gdr4/Spectroscopy/RvsEpochParametersSingle/"
    manifest=requests.get(base+'_data_file_sizes.txt',timeout=35)
    manifest.raise_for_status()
    fields='source_id transit_id rv_validity_flag rv_invalid_reason radial_velocity radial_velocity_error radial_velocity_status obs_time_rv rv_outlier_probability outlier_status expected_sig_to_noise rv_assumed_sb2 raw_radial_velocity_error emission_lines'.split()
    found=[]; where=[]
    for line in manifest.text.splitlines():
        name,size=line.split()
        if not region(sid).startswith(name.split('=')[1].split('/')[0]):continue
        url=base+name[2:]
        with Remote(url,int(size)) as stream:
            p=pq.ParquetFile(stream)
            for k in range(p.num_row_groups):
                q=p.metadata.row_group(k).column(p.schema.names.index('source_id')).statistics
                if not q.min<=sid<=q.max: continue
                print(i,url,k,flush=True)
                a=p.read_row_group(k,columns=fields,use_threads=False)
                part=a.filter(pc.equal(a['source_id'],sid)).to_pandas()
                if len(part):
                    found.append(part)
                    where.append(url+' # row group '+str(k))
    df=pd.concat(found).sort_values('obs_time_rv')
    assert not df.transit_id.duplicated().any() and set(df.source_id)=={sid}
    df.to_csv(out,index=False)
    out.with_suffix('.url').write_text('\n'.join(where)+'\n')
def pixels(i,s):
    row=sample.iloc[i]
    return get(f'tess{i}s{s}.zip','https://mast.stsci.edu/tesscut/api/v0.1/astrocut',dict(x=9,y=9,sector=s,units='px',ra=row.ra,dec=row.dec),timeout=90)
def ancillary(i):
    row=sample.iloc[i]
    gaia(f'field{i}',f"select source_id,ra,dec,phot_g_mean_mag,phot_variable_flag,bp_rp,parallax,pmra,pmdec,ruwe,grvs_mag from gaiadr4.gaia_source where 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{row.ra},{row.dec},0.04)) AND phot_g_mean_mag<19 order by phot_g_mean_mag")
    if i==3:
        for src in ['II/246/out,II/328/allwise,II/363/unwise,II/349/ps1,II/366/catalog,V/154/sdss16','II/366/catalog,II/367/vhs_dr6,II/336/apass9,II/372/xmmom']:
            cone(row,'x'+src[3:6]+'-',src,4)
        for table in ['gaiadr3.astrophysical_parameters','gaiadr4.gaia_source']:
            gaia(table,f'select * from {table} where source_id={row.source_id}')
if __name__=='__main__':
    for i,secs in [(3,[14,74,75,81]),(7,[11,101])]:
        ancillary(i)
        for s in secs:
            try: print(pixels(i,s),flush=True)
            except Exception as e: print(e)
        epochs(i)
