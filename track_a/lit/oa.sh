#!/bin/bash
q=$(python3 -c "import urllib.parse,sys;print(urllib.parse.quote(sys.argv[1]))" "$1")
curl -sL -m 40 "https://api.openalex.org/works?search=$q&per-page=${2:-8}&select=id,title,publication_year,doi,primary_location,authorships" | python3 -c "
import sys,json
d=json.load(sys.stdin)
for w in d.get('results',[]):
    loc=(w.get('primary_location') or {}).get('landing_page_url')
    print(w['publication_year'],'|',w['title'][:110],'|',', '.join(a['author']['display_name'] for a in w['authorships'][:3]),'|',loc)
"
