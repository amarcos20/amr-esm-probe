#!/usr/bin/env bash
# Gera o PDF e a página HTML do preprint a partir de manuscript.md.
# Precisa de pandoc e google-chrome (ou chromium). Saída: site/index.html e site/preprint.pdf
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
{g("affiliation")}\\\\
{g("email")}

**Keywords:** {g("keywords")}
:::
'''
open("build/_preprint.md", "w").write(head + body)
PY
pandoc build/_preprint.md -s --embed-resources --css build/preprint.css --resource-path=. \
  --metadata pagetitle="Preprint: language models and M. tuberculosis resistance variants" \
  --metadata lang=en -o ../site/index.html
CHROME=$(command -v google-chrome || command -v chromium || command -v chromium-browser)
"$CHROME" --headless=new --no-sandbox --disable-gpu --no-pdf-header-footer \
  --print-to-pdf=../site/preprint.pdf ../site/index.html >/dev/null 2>&1
rm -f build/_preprint.md
echo "site/index.html e site/preprint.pdf gerados"
