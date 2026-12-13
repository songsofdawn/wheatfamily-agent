from history import *
out=[]
for r in rows(S/'phase05b/sensitivity/historical_protection.tsv'):
    p=Path(r['path'])
    h=sha(p) if r['scope']=='workspace' else hashlib.sha256(subprocess.check_output(['git','show',r['scope']+':'+p.as_posix()])).hexdigest()
    assert h==r['expected_sha256'],p
    out.append([p.as_posix(),r['scope'],h])
assert sum('/raw/' in a for a,b,c in out)==49
table('logs/protected.tsv','path scope sha256',out)
print('历史保护核验通过',len(out))
