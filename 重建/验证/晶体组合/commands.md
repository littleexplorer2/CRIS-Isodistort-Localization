# 本次 WSL 命令记录

从 /mnt/e/CRIS_REA 启动，使用现有 FC 封装和 set -eu。临时路径由 mktemp 分配。
这是已执行记录。重放须改用新的构建与证据目录，以保持本次指纹可复核。

~~~sh
export FC=/home/devoutwang/cris-fortran-rebuild-20261208.smplUD/work/gfortran
cd 重建
bash 源码/build.sh 源码/build/field2-checked checked
bash 源码/build.sh 源码/build/field2-release release
python3 -B 验证/晶体组合/test_commands.py
python3 -B 验证/标准群型/audit/review_standard.py
printf "VALUE PARENT 194\nVALUE FIELD POLAR\nDISPLAY ISOTROPY\nQUIT\n" | 源码/build/field2-checked/iso_subgroup | grep -E '^GROUP|^PARENT'
mkdir -p 验证/晶体组合/check2-input
cp -r 验证/标准群型/inputs 验证/标准群型/controls 验证/标准群型/input-sha256.txt 验证/标准群型/hall-catalogue.json 验证/晶体组合/check2-input/
/home/devoutwang/cris-fortran-rebuild-20261208.smplUD/work/gfortran --version > 验证/晶体组合/check2-input/compiler-version.txt
sha256sum 源码/build/field2-*/iso_subgroup > 验证/晶体组合/check2-input/compiler-outputs.txt
work=$(mktemp -d /tmp/cris-field-test.XXXXXXXX)
echo "$work"
python3 -B 验证/run_cases.py candidate 验证/晶体组合/check2-input 源码 源码/build/field2-checked/iso_subgroup 源码/build/field2-release/iso_subgroup 验证/晶体组合/check2-run "$work/local"
python3 -B 验证/run_cases.py reference ../vendor/isobyu 验证/晶体组合/check2-run "$work/ref"
python3 -B 验证/标准群型/compare_standard.py 验证/晶体组合/check2-input 源码 验证/晶体组合/check2-run 验证/晶体组合/check2-compare.json
python3 -B 验证/晶体组合/check_fields.py 源码/build/field2-checked/iso_subgroup 源码/build/field2-release/iso_subgroup > 验证/晶体组合/check2-fields.json
cat 验证/晶体组合/check2-fields.json
~~~
