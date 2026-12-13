"""封存和独立只读核验。输入清单只列直接证据及分级核验的入口。"""
from check import *
import json,platform,re
from datetime import datetime,timezone,timedelta
manifest=E/'sha256_manifest.tsv'
def inventory():
    return {p for p in E.rglob('*') if p.is_file() and p!=manifest and not {'tmp','__pycache__'}.intersection(p.relative_to(E).parts)}
def evaluate():
    for p in E.rglob('*.tsv'):
        with p.open(encoding='utf-8-sig',newline='') as f:
            it=csv.reader(f,delimiter='\t',strict=True)
            h=next(it)
            for i,r in enumerate(it,2):assert len(h)==len(r),(p,i)
    for p in E.glob('*.md'):
        for ref in re.findall(r'\]\(([^)]+)\)',p.read_text(encoding='utf8')):
            if not ref.startswith('https://'):assert (E/ref).exists(),(p,ref)
    q={r['claim_id']:r for r in rows(E/'Final_Claim_Traceability.tsv')}
    assert len(q)==32 and all(all(r.values()) for r in q.values())
    st=read(E/'Final_Scientific_State.tsv')
    assert len(st)==39 and {r['grade'] for r in st}==set('ABCDEF')
    decisions=read(E/'Historical_Claim_Reconciliation.tsv')
    assert len(decisions)==69 and {r['action'] for r in decisions}==set('UPDATE KEEP NEW DOWNGRADE REMOVE'.split())
    assert {r['claim_id'] for r in rows(V/'Revised_Claim_Traceability.tsv')}<={r['source_id'] for r in decisions}
    assert len(read(E/'Review_Crosswalk.tsv'))==39
    figures=read(E/'Figure_Source_Mapping.tsv')
    assert len(figures)==48
    assert len({r['pdf'] for r in figures if r['pdf']!='NA'})==46
    for name,col,n in [('Section_Evidence_Map','claim_ids',14),('Historical_Claim_Reconciliation','claim_ids',69),('Review_Crosswalk','claim_id',39),('Final_Figure_Plan','claim_ids',6),('Supplementary_Material_Plan','claim_ids',10),('Remaining_Issue_Register','claim_ids',14)]:
        tab=read(E/(name+'.tsv'))
        assert len(tab)==n,(name,len(tab))
        for r in tab:
            assert set(r[col].split(','))<=q.keys()
            if name=='Final_Figure_Plan':assert set(r['source_keys'].split(','))<={x['key'] for x in figures}
            if r.get('priority') in ['P0','P1'] and name=='Remaining_Issue_Register':assert r['status'].startswith('CLOSED')
    assert set(q)-{k for r in rows(E/'Section_Evidence_Map.tsv') for k in r['claim_ids'].split(',')}=={'Q04','Q07'}
    issues=read(E/'logs/exceptions.tsv')
    assert len(issues)==1 and issues[0]['path'].endswith('phase05a/Phase05A_Handoff.md')
    p=issues[0]['path']
    h={x['scope']:x['sha256'] for x in rows(E/'logs/protected.tsv') if x['path']==p}
    for manifest_name,ver in [('phase05a','90df8011ac8fafd2773d911dbd69bc52beaa6f10'),('phase05b','workspace')]:
        assert h[ver]==next(x['sha256'] for x in rows(S/manifest_name/'sha256_manifest.tsv') if x['path']==p)
    assert len(read(E/'logs/checks.tsv'))==52
    state=(E/'Final_Project_State.md').read_text(encoding='utf8')
    for r in rows(D/'data/block_bootstrap.tsv'):
        if r['stratum']=='ALL':
            f=lambda k:f"{float(r[k])*100:.2f}".replace('-','−')
            assert f"{f('delta')} [{f('low')}, {f('high')}]" in state
    for r in rows(D/'data/order_pairs.tsv'):assert r['I'] in state and r['II'] in state
    for r in rows(C/'Evidence_Grade_Matrix.tsv'):
        if r['family']=='SDR368C':assert r['gene'] in state
    assert all(x in state for x in ['同源竞争未解','首 83 nt','两','0.00032','62/94','39/94','24|322','20|318','UNRESOLVED'])
def inputs():
    files={}
    def add(p,role):
        assert p.is_file(),p
        files.setdefault(p,set()).add(role)
    for r in rows(E/'logs/documents.tsv'):add(Path(r['path']),'历史文档全文索引')
    for r in rows(E/'logs/history.tsv'):add(Path(r['manifest']),'历史输出逐项校验入口')
    for t in ['Final_Scientific_State','Final_Claim_Traceability','Figure_Source_Mapping']:
        for r in rows(E/(t+'.tsv')):
            for k in ['evidence','sources','pdf','png','svg','source','script']:
                if r.get(k,'NA')!='NA':
                    for p in r[k].split(';'):add(Path(p),'裁定或绘图源')
    for p in git('ls-tree','-r','--name-only',base,'projects/SDR').splitlines():
        if re.search(r'phase0[345].*/(figures/[^/]+|overview)\.png$',p) and not re.search('phase05e|pilot',p):add(Path(p),'早期图件总览')
        if p.endswith('/input_manifest.tsv') or p.endswith('/run_manifest.json'):add(Path(p),'历史来源入口')
    for p in [V/'Review_Response_Register.tsv',V/'Revised_Claim_Traceability.tsv',V/'manuscript/manuscript_revised.md',V/'figure_index_final.tsv',S/'phase05e/layout/figure_index_final.tsv',S/'phase05e/review/Review_Issue_Register.tsv',S/'phase05b/sensitivity/historical_protection.tsv',A/'Reviewer_Issue_Matrix.tsv',A/'literature/evidence.tsv',D/'data/queries.tsv',D/'data/legacy_ids.tsv',D/'cache/long.Protein.faa.gz',D/'trees/extended_tips.tsv',Path('AGENTS.md'),Path('PROJECT_CONTEXT.md')]:add(p,'直接复核')
    return files
def seal():
    assert git('rev-parse','HEAD')==base
    remote=git('ls-remote','origin','refs/heads/main').split()[0]
    assert remote==base and not git('diff','--name-only','HEAD')
    check()
    parts=inputs()
    table('input_manifest.tsv','path bytes sha256 role',[(p.as_posix(),p.stat().st_size,sha(p),'；'.join(sorted(parts[p]))) for p in sorted(parts)])
    cfg=dict(stage='06E',date='2026-12-13',created=datetime.now(timezone(timedelta(hours=8))).isoformat(),baseline=base,remote_main=remote,initial_status='main 与 origin/main 一致，工作区干净',status='COMPLETE',scientific_scope='参考内组织获支持，机制 PARTIAL，偏移原因 UNRESOLVED',python=platform.python_version(),platform=platform.platform(),biopython=Bio.__version__,numpy=np.__version__,git=git('--version'),poppler=subprocess.run(['pdftoppm','-v'],capture_output=True,text=True).stderr.splitlines()[0],powershell=subprocess.check_output(['pwsh','-NoProfile','-Command','$PSVersionTable.PSVersion.ToString()']).decode().strip(),inputs=len(parts),commands='logs/commands.md',parameters='复核既存配置计数及四树，不新增抽样。主模型99999次、32项Holm、41双模型情景、三种块划分。详见Final_Project_State.md',source='input_manifest.tsv；大规模保护输入按logs/protected.tsv与logs/history.tsv分层登记',outputs='sha256_manifest.tsv',manual='中文决策报告、英文摘要框架、登记表及查询记录为人工整合，脚本不生成新科研证据')
    (E/'run_manifest.json').write_text(json.dumps(cfg,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
    table('sha256_manifest.tsv','path bytes sha256',[(p.as_posix(),p.stat().st_size,sha(p)) for p in sorted(inventory())])
def verify():
    evaluate()
    out=read(manifest)
    assert len(out)==len(inventory()) and {Path(r['path']) for r in out}==inventory()
    inp=read(E/'input_manifest.tsv')
    for r in inp+out:
        p=Path(r['path'])
        assert p.stat().st_size==int(r['bytes']) and sha(p)==r['sha256'],p
    print('核验通过，直接输入',len(inp),'交付文件（不含校验表）',len(out))
if __name__=='__main__':
    assert not sys.flags.optimize
    if sys.argv[1:]==['seal']:seal()
    else:assert sys.argv[1:]==['verify']
    verify()
