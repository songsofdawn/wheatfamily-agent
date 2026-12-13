from fetch import *
terms=['TRIDC2AG047110','TRIDC2BG049700','TRIDC5AG001910','TRIDC5BG001660','AET2Gv20730300','AET5Gv20030600','"SDR368C" AND wheat','"SDR460A" AND wheat','"TRIDC2AG00000004112"']
run([('paper'+str(i),'https://www.ebi.ac.uk/europepmc/webservices/rest/search?'+urlencode(dict(query=t,format='json',pageSize=20)),300000) for i,t in enumerate(terms)])
