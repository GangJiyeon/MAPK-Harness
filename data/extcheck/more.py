from fetch import *
from inspect_data import a
ids=list(a)[72:]
docs=sorted(set(i['document_chembl_id'] for i in a.values()))
with cf.ThreadPoolExecutor(5) as ex:
 for offset in (1000,2000,3000):
  ex.submit(fetch,(f'actnext{offset}.json',chem(ids,72)[1]+'&offset='+str(offset)))
 ex.submit(fetch,('docs.json','https://www.ebi.ac.uk/chembl/api/data/document.json?limit=1000&only=document_chembl_id,doi,pubmed_id,patent_id,doc_type,title&document_chembl_id__in='+','.join(docs)))
