"""Round 2 (24 Dec 2026). For the non-sponge candidates outside cultures and outside groups that name their own taxa:
current GTDB name, assembly report (coverage, level, organism name), BioSample chain back to the host (place, date, institution),
rRNA/tRNA counts from the GTDB R232 metadata, and the nearest named species by patristic distance in the GTDB R232 tree."""
import pandas as pd, requests, gzip, re, json, time
from concurrent.futures import ThreadPoolExecutor
H={'User-Agent':'python-requests'}
IDS='''GCA_965262695.1 GCA_965263415.1 GCA_965223805.1 GCA_965223865.1 GCA_965248185.1 GCA_963666025.1 GCA_963667985.1 GCA_963676235.1 GCA_963676045.1
GCA_963667555.1 GCA_963675495.1 GCA_963662735.1 GCA_963666555.1 GCA_963682135.1 GCA_028279745.1'''.split()
def J(u,**k):
    for i in range(3):
        try:
            r=requests.get(u,headers=H|k.get('h',{}),timeout=60)
            if r.status_code==200: return r.json()
        except Exception: pass
        time.sleep(1.5)
    return {}
KEEP=['organism','host','host scientific name','geographic location (country and/or sea)','geographic location (region and locality)','geographic location (latitude)','geographic location (longitude)','geographic location (depth)','collection date','collecting institution','sample collection institution','GAL','project name','isolation source','isolation_source','environmental medium','local environmental context','broad-scale environmental context','sample derived from','tolid','ToLID','habitat','strain','culture or strain id','geo_loc_name','lat_lon','collection_date','assembly software','completeness score','contamination score','completeness software','binning software','sequencing method','specimen_voucher']
def bios(acc):
    j=J(f'https://www.ebi.ac.uk/biosamples/samples/{acc}.json'); c=j.get('characteristics',{})
    return {k:c[k][0].get('text','') for k in c if k in KEEP or k.lower() in KEEP}, j.get('name','')
def one(a):
    d=dict(acc=a); r=(J(f'https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{a}/dataset_report').get('reports') or [{}])[0]
    ai=r.get('assembly_info',{}); st=r.get('assembly_stats',{}); d.update(ncbi_name=r.get('organism',{}).get('organism_name'),level=ai.get('assembly_level'),status=ai.get('assembly_status'),date=ai.get('release_date'),method=ai.get('assembly_method'),bioproject=ai.get('bioproject_accession'),coverage=st.get('genome_coverage'),n50=st.get('contig_n50'),contigs=st.get('number_of_contigs'),size=st.get('total_sequence_length'),submitter=ai.get('submitter'))
    b=ai.get('biosample',{}).get('accession'); chain=[]
    while b and len(chain)<4:
        c,n=bios(b); chain.append((b,n,c)); m=re.search(r'SAM[END]A?\d+',c.get('sample derived from','')); b=m.group(0) if m and m.group(0)!=b else None
    d['chain']=chain; g=J(f'https://gtdb-api.ecogenomic.org/search/gtdb?search={a.split(".")[0]}&page=1&itemsPerPage=3').get('rows') or [{}]
    d['gtdb_now']=g[0].get('gtdbTaxonomy'); return d
with ThreadPoolExecutor(3) as ex: D=list(ex.map(one,IDS))
m=pd.read_csv('../../.moonshot-local/ar53_metadata.tsv.gz',sep='\t',low_memory=False); m['b']=m.accession.str[3:].str.split('.').str[0].str.replace('GCF_','GCA_')
# tree
nw=gzip.open('../../.moonshot-local/ar53.tree.gz','rt').read().strip(); par=[-1];ln=[0.0];lab=['']; cur=0; leaves={}
tok=re.findall(r"\(|\)|,|;|'[^']*'|:[^,();]+|[^,();:']+",nw)
for t in tok:
    if t=='(': par.append(cur);ln.append(0);lab.append('');cur=len(par)-1
    elif t==',': par.append(par[cur]);ln.append(0);lab.append('');cur=len(par)-1
    elif t==')': cur=par[cur]
    elif t==';': break
    elif t[0]==':': ln[cur]=float(t[1:])
    else: lab[cur]=t.strip("'")
ch=set(par); leaves={lab[i][3:].split('.')[0].replace('GCF_','GCA_'):i for i in range(len(par)) if i not in ch and re.match(r'(GB|RS)_GC',lab[i])}
print('tree leaves',len(leaves))
rep=m[m.gtdb_representative.astype(str)=='t'].set_index('b'); sp=rep.gtdb_taxonomy.str.split(';s__').str[1]
named=[b for b in leaves if b in sp.index and not re.search(r' sp\d+$',sp[b])]
def up(i):
    o={};d=0
    while i!=-1: o[i]=d;d+=ln[i];i=par[i]
    return o
def near(b,k=4):
    A=up(leaves[b]);res=[]
    for n in named:
        i=leaves[n];d=0
        while i not in A: d+=ln[i];i=par[i]
        res.append((round(d+A[i],3),sp[n],n,str(rep.gtdb_type_designation_ncbi_taxa.get(n,''))[:22] if 'gtdb_type_designation_ncbi_taxa' in rep else ''))
    return sorted(res)[:k]
for d in D:
    b=d['acc'].split('.')[0]; r=rep.loc[b] if b in rep.index else None
    if r is not None:
        for c in ['ssu_count','lsu_23s_count','lsu_5s_count','trna_aa_count','checkm2_completeness','checkm2_contamination','ambiguous_bases','coding_density','protein_count','gc_percentage','genome_size']: d[c]=r.get(c)
        d['near']=near(b); d['cluster_n']=int((m.gtdb_genome_representative==r.accession).sum())
        d['members']=[(x.accession[3:],str(x.ncbi_isolation_source)[:40],str(x.ncbi_country)[:25] if 'ncbi_country' in m else '') for x in m[m.gtdb_genome_representative==r.accession].itertuples()][:8]
json.dump(D,open('data/round2_details.json','w',encoding='utf-8'),indent=1,default=str)
for d in D:
    print('\n##',d['acc'],'|',d.get('gtdb_now'),'|',d['ncbi_name'],'|',d['level'],d['status'],d['date'],'cov',d['coverage'],'contigs',d['contigs'],'size',d['size'],'| 16S/23S/5S',d.get('ssu_count'),d.get('lsu_23s_count'),d.get('lsu_5s_count'),'tRNAaa',d.get('trna_aa_count'),'cm2',d.get('checkm2_completeness'),d.get('checkm2_contamination'),'N',d.get('ambiguous_bases'),'| cluster',d.get('members'))
    print('  near:',d.get('near'))
    for b,n,c in d['chain']: print('  ',b,'|',n[:40],'|',{k:str(v)[:70] for k,v in c.items() if k not in('completeness software','binning software','assembly software','sequencing method')})
