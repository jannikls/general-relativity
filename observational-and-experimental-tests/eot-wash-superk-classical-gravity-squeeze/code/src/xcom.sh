#!/bin/bash
set -euo pipefail
curl -fsSL --max-time 40 --data 'Formula=H2O&Name=water&Graph0=on&NumAdd=1&Energies=20%0D%0A22%0D%0A24%0D%0A28%0D%0A34%0D%0A40%0D%0A60%0D%0A80&WindowXmin=20&WindowXmax=80&ResizeFlag=on' 'https://physics.nist.gov/cgi-bin/Xcom/xcom3_2' -o data/raw/xcom.html
grep -i '2.000E+01' data/raw/xcom.html
