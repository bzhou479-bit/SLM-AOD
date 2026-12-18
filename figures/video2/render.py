import os as _os; ROOT=_os.environ.get('SLMAOD_ROOT', _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))))
import subprocess, os
from playwright.sync_api import sync_playwright
FPS,T=30,16
ff=subprocess.Popen(["ffmpeg","-y","-loglevel","error","-f","image2pipe","-framerate",str(FPS),"-c:v","mjpeg","-i","-",
 "-c:v","libx264","-crf","18","-preset","veryfast","-pix_fmt","yuv420p","-movflags","+faststart","tmp_render.mp4"],stdin=subprocess.PIPE)
with sync_playwright() as p:
    b=p.chromium.launch(); pg=b.new_page(viewport={"width":1920,"height":1080})
    pg.goto("file://"+ROOT+"/figures/video2/stage.html"); pg.wait_for_timeout(400)
    for k in range(FPS*T):
        pg.evaluate(f"render({k/FPS})"); ff.stdin.write(pg.screenshot(type="jpeg",quality=92))
    b.close()
ff.stdin.close()
if ff.wait()==0: os.replace("tmp_render.mp4","AOD_beam_sweep_on_SLM_912nm.mp4"); print("ok")
