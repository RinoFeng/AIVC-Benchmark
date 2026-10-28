"""Summarize paired original-SE branches; do not merge absolute scANVI scores."""
from common import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def main():
 out=R/'comparison';out.mkdir(exist_ok=True);frames=[];summ=[]
 for b in ['unadapted','diagonal']:
  st=R/b/'state';assert (st/'sle_c3/COMPLETE.json').exists()
  frames.append(pd.read_csv(st/'sle_c3/rankings.csv').assign(branch=b))
  summ.append(pd.read_csv(st/'parse_test_summary.csv').assign(branch=b))
 f=pd.concat(frames);f.to_csv(out/'C3_Flare_rankings.csv',index=False);s=pd.concat(summ);s.to_csv(out/'parse_validation.csv',index=False)
 types=sorted(f.cell_type.unique());rows=[]
 for ct in types:
  v=f[f.cell_type.eq(ct)].pivot(index='cytokine',columns='branch',values='rank');rho=v.unadapted.corr(v.diagonal,method='spearman');top=sorted(set(v.nsmallest(10,'unadapted').index)|set(v.nsmallest(10,'diagonal').index));overlap=len(set(v.nsmallest(10,'unadapted').index)&set(v.nsmallest(10,'diagonal').index));rows.append(dict(cell_type=ct,spearman=rho,top10_overlap=overlap))
  v=v.loc[top];fig,ax=plt.subplots(figsize=(7,max(5,len(v)*.35)));im=ax.imshow(v,aspect='auto',vmin=1,vmax=90,cmap='viridis_r');ax.set_xticks(range(2),v.columns,fontsize=13);ax.set_yticks(range(len(v)),v.index,fontsize=11);ax.set_title(ct+' | C3 Flare direction ranks\nExploratory frozen-SE comparison',fontsize=14);fig.colorbar(im,ax=ax,label='Rank');fig.tight_layout();fig.savefig(out/('rank_'+ct.replace('/','_').replace(' ','_')+'.png'),dpi=180);plt.close(fig)
 pd.DataFrame(rows).to_csv(out/'ranking_stability.csv',index=False)
 text='# 原始SE＋Healthy辅助重训：结果\n\n两条分支均正式完成，范围与限制见上级protocol_and_execution_zh.md。不是scANVI，不是原版gene-decoder监督训练。\n\n## Parse留出验证\n\n'+s.to_csv(index=False)+'\n\n## C3 Flare排名\n\n病人等权，14支持类型；diagonal分支对Flare/Healthy使用同一个冻结变换，因而目标signature也受到固定缩放。排名不是疗效证据。\n'
 for ct in types:text+='\n### '+ct+'\n\n!['+ct+'](rank_'+ct.replace('/','_').replace(' ','_')+'.png)\n'
 (out/'result_report_zh.md').write_text(text);js(out/'COMPLETE.json',{'branches_complete':True,'scientific_validation_pass':False,'exploratory':True})
if __name__=='__main__':main()
