import sys
from playwright.sync_api import sync_playwright
H='/home/claude/slm-aod/anim3d/'
with sync_playwright() as p:
    b=p.chromium.launch(); pg=b.new_page(viewport={"width":1920,"height":1080})
    pg.goto("file://"+H+"stage.html"); pg.wait_for_timeout(300)
    for t in [4.0,7.0,15.5]:
        pg.evaluate(f"render({t})"); pg.screenshot(path=H+f"s_{t}.jpg",type="jpeg",quality=80)
    pg2=b.new_page(viewport={"width":860,"height":1900}); pg2.goto("file://"+H+"hologram_3d_trap_912nm.html"); pg2.wait_for_timeout(500)
    pg2.screenshot(path=H+"w1.png",full_page=True)
    errs=[]; pg2.on("pageerror",lambda e: errs.append(str(e)))
    b.close()
