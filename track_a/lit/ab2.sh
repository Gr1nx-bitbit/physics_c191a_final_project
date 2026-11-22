#!/bin/bash
for id in "$@"; do
curl -sL -m 40 "https://arxiv.org/abs/$id" | python3 -c "
import sys,re,html
t=sys.stdin.read()
ti=re.search(r'<title>(.*?)</title>',t,re.S)
ab=re.search(r'name=\"citation_abstract\" content=\"(.*?)\"',t,re.S) or re.search(r'<blockquote class=\"abstract[^>]*>(.*?)</blockquote>',t,re.S)
au=re.findall(r'name=\"citation_author\" content=\"(.*?)\"',t)
dt=re.search(r'name=\"citation_date\" content=\"(.*?)\"',t)
print('$id',dt.group(1) if dt else '',html.unescape(ti.group(1).strip()) if ti else '');print('  ',';'.join(au[:5]));print('  ',html.unescape(re.sub('<.*?>','',ab.group(1)))[:1600].replace('\n',' ') if ab else 'NO ABSTRACT');print()
"
sleep 2
done
