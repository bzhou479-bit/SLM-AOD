import os as _os; ROOT=_os.environ.get('SLMAOD_ROOT', _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))))
from playwright.sync_api import sync_playwright
with sync_playwright() as p:
    b=p.chromium.launch(); pg=b.new_page(viewport={"width":860,"height":1200})
    m=[];pg.on("pageerror",lambda e:m.append(str(e)));pg.on("console",lambda e:m.append(e.text))
    pg.goto("file://"+ROOT+"/figures/pstar2/pstar_vs_T_912nm.html"); pg.wait_for_timeout(300)
    pg.screenshot(path="a.png",full_page=True)
    pg.evaluate("document.getElementById('T').value=11;draw()"); pg.screenshot(path="b.png",full_page=True)
    pg.evaluate("document.getElementById('holo').checked=false;draw()"); pg.screenshot(path="c.png",full_page=True)
    print(m); b.close()
