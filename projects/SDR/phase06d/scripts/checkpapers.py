from external import *
import csv
old=[r['old_hit'].split('.')[0] for r in csv.DictReader((P/'data/legacy_ids.tsv').open(),delimiter='\t')]
for j,t in enumerate(old+['"LOC123189799"','"menthone reductase" AND Triticeae']):
 fetch(ep(j+17,t));time.sleep(.4)
