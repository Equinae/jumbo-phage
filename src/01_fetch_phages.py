import os, time
from Bio import Entrez

Entrez.email = os.environ['ENTREZ_EMAIL']
key = os.environ.get('NCBI_API_KEY')
if key:
    Entrez.api_key = key
os.makedirs('data/raw', exist_ok=True)

QUERIES = {
    'refseq': 'Caudoviricetes[Organism] AND "complete genome"[Title] AND srcdb_refseq[PROP] AND 10000:1000000[SLEN]',
    'jumbo':  'Caudoviricetes[Organism] AND "complete genome"[Title] AND 200000:1000000[SLEN]',
}
BATCH = 100

def fetch_set(name, term):
    h = Entrez.esearch(db='nucleotide', term=term, usehistory='y', retmax=0)
    r = Entrez.read(h); h.close()
    count, webenv, qk = int(r['Count']), r['WebEnv'], r['QueryKey']
    print(f'{name}: {count} records found', flush=True)
    if os.environ.get('COUNT_ONLY'):
        return
    for start in range(0, count, BATCH):
        path = f'data/raw/{name}_{start:06d}.gb'
        if os.path.exists(path):
            continue                      # makes the script safe to restart
        for attempt in range(3):
            try:
                h = Entrez.efetch(db='nucleotide', rettype='gb', retmode='text',
                                  retstart=start, retmax=BATCH, webenv=webenv, query_key=qk)
                text = h.read(); h.close()
                open(path, 'w').write(text)
                break
            except Exception as e:
                print('  retry', start, e, flush=True); time.sleep(3)
        else:
            print('  FAILED batch', start, flush=True)
        time.sleep(0.4)
        print(f'  {name}: {min(start + BATCH, count)}/{count}', flush=True)

if __name__ == '__main__':
    for n, t in QUERIES.items():
        fetch_set(n, t)