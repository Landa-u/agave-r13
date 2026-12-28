#!/bin/bash
# corre un comando con tope de memoria; si se pasa, muere solo el
# uso: tools/con_memoria.sh [-m 4G] comando args...
M=4G; [ "$1" = -m ] && { M=$2; shift 2; }
systemctl --user set-property --runtime agave.slice MemoryMax=9G MemorySwapMax=1G
until [ "$(awk '/MemAvailable/{print int($2/1024)}' /proc/meminfo)" -gt "${AGAVE_MEM_MIN:-2500}" ]; do sleep 10; done
exec systemd-run --user --scope -q --slice=agave.slice -p MemoryMax=$M -p MemorySwapMax=0 "$@"
