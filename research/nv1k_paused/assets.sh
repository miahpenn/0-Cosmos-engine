set -euo pipefail
dest=$1
src=$2
mkdir -m 700 "$dest"
cd "$dest"
curl --fail --silent --show-error --location --max-time 90 'https://archive.ubuntu.com/ubuntu/pool/main/l/linux-signed/linux-image-6.8.0-155-generic_6.8.0-155.155_amd64.deb' -o kernel.deb
curl --fail --silent --show-error --location --max-time 90 'https://archive.ubuntu.com/ubuntu/pool/main/b/busybox/busybox-static_1.36.1-6ubuntu3.1_amd64.deb' -o box.deb
sha256sum -c <<'PINS'
eab1d540837a2c00ef51d32292eeaebff4513356c8de77de90889c989b1723fd  kernel.deb
944b2728f53ceb3916cec2c962873c9951e612408099601751db2a0a5d81e0ed  box.deb
PINS
dpkg-deb -x kernel.deb inputs
dpkg-deb -x box.deb inputs
cp inputs/boot/vmlinuz-6.8.0-155-generic vmlinuz
/usr/bin/python3 -I -S -B "$src/build.py" inputs/usr/bin/busybox "$src/init" guest.cpio
sha256sum -c <<'PINS'
83c9ad01c3198d234cdf451e416bb10f969c369b04855be1b5bcf9133b0c13cd  vmlinuz
c7e4c22916ee479b1163314b4c25d1e00c0db80649f131c1ead2c03668b188da  guest.cpio
PINS
