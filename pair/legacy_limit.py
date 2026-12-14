import subprocess
import sys
import time

with subprocess.Popen(sys.argv[1:], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True) as job:
    for line in job.stdout:
        print(line.rstrip(), flush=True)
        if line.strip() == "BEGIN_SOLVE":
            start = time.monotonic()
            try:
                out, _ = job.communicate(input="go\n", timeout=96)
            except subprocess.TimeoutExpired:
                job.kill()
                out, _ = job.communicate()
                print(out, flush=True)
                if "END_SOLVE" not in out:
                    print("LIMIT solver stopped after", time.monotonic()-start, "seconds")
                break
            print(out, flush=True)
            sys.exit(job.returncode)
    else:
        sys.exit(job.wait() or 1)
