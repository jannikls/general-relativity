"""Additional local small-W study. Use exact same source, divide all output frequencies by 100."""
import concurrent.futures,hashlib,subprocess,pathlib,tempfile,shutil,csv,decimal
D=decimal.Decimal
src=pathlib.Path(__file__).parent.resolve()
logs=src.parent/'logs'
with tempfile.TemporaryDirectory(dir=src.parent) as tmp:
    path=pathlib.Path(tmp)
    for name in ['direct.hpp','angular.hpp','radial.hpp','ball.hpp','build.sh','odd.hpp','odd_generated.hpp','odd_solver.hpp']:
        shutil.copyfile(src/name,path/name)
    with (src.parent/'refinement.csv').open('w') as f:
        out=csv.writer(f)
        out.writerow(['grid','id','original_error','smaller_W_error','error_ratio','W_1e-9_S_real','W_1e-9_S_imag','W_1e-10_S_real','W_1e-10_S_imag','new_limit_real','new_limit_imag'])
        for name,folder in [('main.cpp','logs'),('odd_main.cpp','odd_logs')]:
            t=(src/name).read_text()
            assert t.count('long scale=1000000;')==1
            (path/'main.cpp').write_text(t.replace('long scale=1000000;','long scale=100000000;').replace("])*1000000*10/","])*100000000*10/"))
            subprocess.run(['bash','build.sh'],cwd=tmp,check=True)
            count=int(subprocess.check_output(['./release'],cwd=tmp))
            print(name,count,'cases, local 512, executable',hashlib.sha256((path/'release').read_bytes()).hexdigest(),flush=True)
            def run(k):
                old=(src.parent/folder/'arm64'/f'release_512_{k:02}.log').read_text().splitlines()
                s=subprocess.check_output(['./release','512',str(k)],text=True,cwd=tmp).splitlines()
                assert s[-1]==f'PASS {k}' and s[-5].split()[1:4]==old[-3].split()[1:4]
                initial=D(old[-2].split()[3]);new=D(s[-2].split()[3])
                assert new<initial/1000,(k,new)
                return [folder,k,initial,new,initial/new]+s[-4].split()[2:4]+s[-3].split()[2:4]+s[-2].split()[1:3]
            with concurrent.futures.ThreadPoolExecutor(3) as pool:
                for row in pool.map(run,range(count)):
                    out.writerow(row);f.flush()
                    print(*row[:5],flush=True)
