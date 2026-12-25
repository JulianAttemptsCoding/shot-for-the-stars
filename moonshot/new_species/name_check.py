"""Is a name (or epithet) already used? Checks SeqCode Registry (autocomplete, includes unvalidated names; plus the newest names of any
status), LPSN search, NCBI Taxonomy, GTDB, GBIF (homonyms under other codes, genus names only), Europe PMC (journals and preprints,
including bioRxiv) and Zenodo (all versions). Usage: python name_check.py "Genus epithet" ... ; a name that must be found is run first as control."""
import requests, re, sys, time, json
H={'User-Agent':'python-requests'}
def G(u,**p):
    for i in range(3):
        try:
            r=requests.get(u,params=p,headers=H,timeout=45)
            if r.status_code==200: return r
        except Exception: pass
        time.sleep(2)
    return None
def js(r):
    try: return r.json()
    except Exception: return None
def check(name):
    w=name.split(); key=w[-1]; o={'name':name}
    j=js(G('https://registry.seqco.de/names/autocomplete.json',q=key)); o['seqcode_epithet_or_genus']=[x['value'] for x in j][:6] if j is not None else 'FAILED'
    r=G('https://lpsn.dsmz.de/search',word=key); t=re.sub(r'<[^>]+>',' ',r.text) if r else ''
    o['lpsn_hits']=sorted(set(re.findall(r'(?:Candidatus )?[A-Z][a-z]+ '+key+r'\b' if len(w)>1 else r'\b'+key+r'\b',t)))[:6] if r else 'FAILED'
    j=js(G('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',db='taxonomy',term=f'{name}[All Names] OR Candidatus {name}[All Names]',retmode='json')); o['ncbi_tax']=j['esearchresult']['count'] if j else 'FAILED'; time.sleep(.4)
    j=js(G('https://gtdb-api.ecogenomic.org/search/gtdb',search=name,page=1,itemsPerPage=3)); o['gtdb']=j.get('totalRows') if j else 'FAILED'
    j=js(G('https://www.ebi.ac.uk/europepmc/webservices/rest/search',query=f'"{name}"',format='json',pageSize=3)); o['europepmc']=(j['hitCount'],[x.get('title','')[:70] for x in j['resultList']['result']]) if j else 'FAILED'
    j=js(G('https://zenodo.org/api/records',q=f'"{name}"',all_versions='true',size=3)); o['zenodo']=(j['hits']['total'],[x['metadata']['title'][:60] for x in j['hits']['hits']]) if j else 'FAILED'
    if len(w)==1:
        j=js(G('https://api.gbif.org/v1/species/match',name=name,rank='GENUS',strict='true')); o['gbif_genus']=(j.get('matchType'),j.get('scientificName'),j.get('kingdom')) if j else 'FAILED'
    return o
if __name__=='__main__':
    for n in sys.argv[1:]: print(json.dumps(check(n),ensure_ascii=False))
