from playwright.sync_api import sync_playwright
H='/home/claude/slm-aod/anim3d/'
with sync_playwright() as p:
    b=p.chromium.launch(); pg=b.new_page(viewport={"width":860,"height":1900}); errs=[]; pg.on("pageerror",lambda e: errs.append(str(e)))
    pg.goto("file://"+H+"hologram_3d_trap_912nm.html"); pg.wait_for_timeout(400)
    pg.click("text=387 µs"); pg.fill("#tau","5"); pg.dispatch_event("#tau","input"); pg.wait_for_timeout(300)
    pg.screenshot(path=H+"w2.png",full_page=True); print(errs)
    b.close()
