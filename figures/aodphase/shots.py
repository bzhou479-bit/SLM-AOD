import os as _os; ROOT=_os.environ.get('SLMAOD_ROOT', _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))))
from playwright.sync_api import sync_playwright
import sys
with sync_playwright() as p:
    b=p.chromium.launch(); pg=b.new_page(viewport={"width":1920,"height":1080})
    msgs=[];pg.on("console",lambda m:msgs.append(m.text));pg.on("pageerror",lambda e:msgs.append(str(e)))
    pg.goto("file://"+ROOT+"/figures/aodphase/stage.html"); pg.wait_for_timeout(300)
    for s in sys.argv[1:]:
        pg.evaluate(f"render({s})"); pg.screenshot(path=f"s_{s}.jpg",type="jpeg",quality=85)
    print(msgs); b.close()
