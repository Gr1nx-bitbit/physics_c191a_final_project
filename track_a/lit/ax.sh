#!/bin/bash
# usage: ax.sh "query" [max]
q=$(python3 -c "import urllib.parse,sys;print(urllib.parse.quote(sys.argv[1]))" "$1")
curl -sL -m 40 "https://export.arxiv.org/api/query?search_query=$q&max_results=${2:-8}&sortBy=relevance" | python3 -c "
import sys,re
t=sys.stdin.read()
for e in t.split('<entry>')[1:]:
    g=lambda k: re.search('<%s>(.*?)</%s>'%(k,k),e,re.S).group(1).strip().replace('\n',' ')
    print(g('id').split('/abs/')[1],g('published')[:10],'|',g('title')[:110])
"
