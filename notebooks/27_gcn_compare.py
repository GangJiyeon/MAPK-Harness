"""Fixed molecular GCN vs nested RF G on exactly the same outer scaffolds."""
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from torch import nn
from rdkit import Chem
from sklearn.metrics import r2_score
from sklearn.model_selection import GroupKFold

from importlib import import_module
descriptors = import_module("18_features").descriptors
ROOT = Path(__file__).resolve().parents[1]
EPOCHS = 50


def graph(m):
    # Binary bonds, self-loops, symmetric degree normalization.
    a = Chem.GetAdjacencyMatrix(m).astype(np.float32) + np.eye(m.GetNumAtoms(), dtype=np.float32)
    norm = a.sum(1)**-.5
    a = a * norm[:, None] * norm[None, :]
    nodes = []
    for atom in m.GetAtoms():
        cip = atom.GetPropsAsDict().get('_CIPCode')
        nodes.append([atom.GetAtomicNum()==z for z in (5,6,7,8,9,15,16,17,35,53)] +
                     [atom.GetDegree()==i for i in range(5)] +
                     [atom.GetIsAromatic(), atom.IsInRing(), atom.GetFormalCharge(),
                      atom.GetTotalNumHs()/3, atom.GetMass()/100, cip=='R', cip=='S',
                      atom.GetChiralTag()!=Chem.ChiralType.CHI_UNSPECIFIED] +
                     [atom.IsInRingSize(i) for i in range(3,8)] +
                     [sum(b.GetBondTypeAsDouble()==k for b in atom.GetBonds()) for k in (2,3)])
    return torch.tensor(nodes,dtype=torch.float32), torch.from_numpy(a)


class GCN(nn.Module):
    def __init__(self, width):
        super().__init__()
        self.layers = nn.ModuleList(nn.Linear(i,48) for i in (width,48,48))
        self.head = nn.Sequential(nn.Linear(102,64),nn.ReLU(),nn.Dropout(.15),nn.Linear(64,1))

    def forward(self,x,a,mask,props):
        for layer in self.layers:
            x = torch.relu(layer(torch.bmm(a,x))) * mask
        pooled = torch.cat([x.sum(1)/mask.sum(1), x.amax(1), props],1)
        return self.head(pooled).flatten()


def metrics(y,p):
    return dict(R2=r2_score(y,p), MAE=np.abs(y-p).mean(), RMSE=np.sqrt(np.mean((y-p)**2)))


def main(version='v2'):
    DATA = ROOT/'data/processed'/version
    prefix = '08' if version == 'v3' else '02'
    torch.set_num_threads(3)
    torch.use_deterministic_algorithms(True)
    df = pd.read_csv(DATA/'dataset_biochem.csv')
    y = df.pIC50.to_numpy()
    folds = np.zeros(len(y), dtype=int)
    m = df['Ligand SMILES'].map(Chem.MolFromSmiles)
    props = torch.tensor(np.stack(m.map(descriptors)),dtype=torch.float32)
    gs = list(m.map(graph))
    n = max(len(x) for x,_ in gs)
    X = torch.zeros(len(gs),n,gs[0][0].shape[1])
    A = torch.zeros(len(gs),n,n)
    mask = torch.zeros(len(gs),n,1)
    for i,(x,a) in enumerate(gs):
        X[i,:len(x)] = x
        A[i,:len(x),:len(x)] = a
        mask[i,:len(x)] = 1
    target = torch.tensor(y,dtype=torch.float32)
    groups = df.scaffold.to_numpy()
    print('graph tensor', X.shape)

    def fit(tr,va,epochs,seed,select):
        assert set(groups[tr]).isdisjoint(groups[va])
        torch.manual_seed(seed)
        model = GCN(X.size(-1))
        opt = torch.optim.AdamW(model.parameters(), lr=.003)
        desc = (props-props[tr].mean(0))/props[tr].std(0).clamp_min(1e-6)
        mu,sd = target[tr].mean(),target[tr].std()
        train = torch.as_tensor(tr)
        def batch(idx):
            return model(X[idx],A[idx],mask[idx],desc[idx])
        curve = []
        for epoch in range(epochs):
            model.train()
            for idx in train[torch.randperm(len(tr))].split(64):
                opt.zero_grad()
                loss = nn.functional.mse_loss(batch(idx),(target[idx]-mu)/sd)
                loss.backward()
                opt.step()
            if select or epoch+1==epochs:
                model.eval()
                with torch.no_grad():
                    pred = (torch.cat([batch(ids) for ids in torch.as_tensor(va).split(128)])*sd+mu).numpy()
                if select:
                    curve.append(r2_score(y[va],pred))
        return curve if select else pred

    rows, curves = [], []
    oof = np.full(len(y),np.nan)
    for fold,(tr,te) in enumerate(GroupKFold(5).split(X,groups=groups),1):
        folds[te] = fold
        scores = []
        for j,(u,v) in enumerate(GroupKFold(3).split(tr,groups=groups[tr]),1):
            scores.append(fit(tr[u],tr[v],EPOCHS,fold*100+j,True))
            print('outer',fold,'inner',j,'done')
        avg = np.mean(scores,axis=0)
        epochs = int(np.argmax(avg))+1
        curves.extend(dict(fold=fold,epoch=k+1,inner_R2=s) for k,s in enumerate(avg))
        oof[te] = fit(tr,te,epochs,fold,False)
        rows.append(dict(fold=fold,model='GCN',n=len(te),epochs=epochs,**metrics(y[te],oof[te])))
        print(rows[-1])
    assert np.isfinite(oof).all()
    pd.DataFrame(curves).to_csv(ROOT/f'study/{prefix}-inner.csv',index=False)
    pd.DataFrame(dict(row=df.index,fold=folds,actual=y,gcn=oof)).to_csv(
        DATA/'gcn_oof.csv',index=False)
    pd.DataFrame(rows).to_csv(DATA/'gcn_outer.csv',index=False)
    if (DATA/'g_nested_oof.csv').exists():
        compare(version)
    print('pooled',metrics(y,oof))


def compare(version):
    data = ROOT/'data/processed'/version
    prefix = '08' if version == 'v3' else '02'
    rf = pd.read_csv(data/'g_nested_oof.csv')
    gcn = pd.read_csv(data/'gcn_oof.csv')
    for k in ('row','fold','actual'):
        np.testing.assert_array_equal(rf[k],gcn[k])
    epochs = pd.read_csv(data/'gcn_outer.csv').set_index('fold').epochs
    both = rf.assign(gcn=gcn.gcn)
    rows = []
    for fold,group in both.groupby('fold'):
        for name,col in [('RF G','predicted'),('GCN','gcn')]:
            rows.append(dict(fold=fold,model=name,n=len(group),
                             epochs=epochs[fold] if name=='GCN' else None,
                             **metrics(group.actual.to_numpy(),group[col].to_numpy())))
    result = pd.DataFrame(rows)
    result.to_csv(ROOT/f'study/{prefix}-compare.csv',index=False)
    both.to_csv(data/'gcn_comparison_oof.csv',index=False)
    print(result.groupby('model')[['R2','MAE','RMSE']].mean())


if __name__ == '__main__':
    import argparse
    cli = argparse.ArgumentParser()
    cli.add_argument("--version",choices=["v2","v3"],default="v2")
    cli.add_argument("--compare-only",action="store_true")
    args = cli.parse_args()
    (compare if args.compare_only else main)(args.version)
