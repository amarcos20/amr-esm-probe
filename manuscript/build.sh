#!/usr/bin/env bash
# Gera o PDF e a página HTML do manuscrito a partir de manuscript.md.
# Precisa de pandoc e google-chrome (ou chromium). Saída: site/index.html e site/manuscript.pdf
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p build ../site
python3 - <<'PY'
import re
s = open("manuscript.md").read()
fm, body = s.split("---\n")[1], s.split("---\n", 2)[2]
g = lambda k: re.search(rf'^{k}: "(.*)"$', fm, re.M).group(1)
head = f'''---
title: "{g("title")}"
author: "{g("author")}"
---

::: {{.author-extra}}
{g("affiliation")}\\
{g("email")}

Draft manuscript. Not peer reviewed and not yet posted to a preprint server.

Keywords: {g("keywords")}
:::
'''
open("build/_manuscript.md", "w").write(head + body)
PY
pandoc build/_manuscript.md -s --embed-resources --css build/manuscript.css --resource-path=. \
  --metadata pagetitle="Manuscript: language models and M. tuberculosis resistance variants" \
  --metadata lang=en -o ../site/index.html
CHROME=$(command -v google-chrome || command -v chromium || command -v chromium-browser)
"$CHROME" --headless=new --no-sandbox --disable-gpu --no-pdf-header-footer \
  --print-to-pdf=../site/manuscript.pdf ../site/index.html >/dev/null 2>&1
rm -f build/_manuscript.md
echo "site/index.html e site/manuscript.pdf gerados"
