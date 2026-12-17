import glob,collections,json,re
pc={i['assaysourceid']:i for p in glob.glob('pc*.json') for i in list(json.load(open(p))['result'].values())[1:]}
a={i['assay_chembl_id']:i for i in json.load(open('assays.json'))['assays']}
act=[i for p in glob.glob('act*.json') for i in json.load(open(p))['activities']]
if __name__=='__main__':
 print(len(pc),collections.Counter(i['currentsourcename'] for i in pc.values()),len(act),collections.Counter((i['standard_relation'],i['standard_units'],i['data_validity_comment']) for i in act))
 for k,v in collections.Counter(i['assay_chembl_id'] for i in act).items():print(k[6:],pc.get(k,{}).get('aid','-'),v,a[k]['description'][:95])
