import subprocess,json,concurrent.futures as cf, time
def fetch(pair):
 name,url=pair
 subprocess.run(['curl','-sSL','--retry','2','--max-time','80',url,'-o',name])
def chem(ids,n):
 return (f'act{n}.json','https://www.ebi.ac.uk/chembl/api/data/activity.json?standard_type=IC50&limit=1000&only=activity_id,assay_chembl_id,molecule_chembl_id,canonical_smiles,standard_relation,standard_units,document_chembl_id,data_validity_comment&assay_chembl_id__in='+','.join(ids))
if __name__=='__main__':
 ids=[a['assay_chembl_id'] for a in json.load(open('assays.json'))['assays']]
 pc=json.load(open('all.json'))['esearchresult']['idlist']
 with cf.ThreadPoolExecutor(4) as ex:
  for i in range(0,len(ids),36):ex.submit(fetch,chem(ids[i:i+36],i))
  for i in range(0,len(pc),150):
   ex.submit(fetch,(f'pc{i}.json','https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pcassay&retmode=json&id='+','.join(pc[i:i+150])))
   time.sleep(.55)
