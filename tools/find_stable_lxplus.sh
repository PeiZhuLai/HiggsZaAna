#!/bin/bash
# 找適合開 tmux 的 lxplus 節點：uptime 在 1h–2 天之間，且剩餘記憶體足夠
# 用法：./find_stable_lxplus.sh [最低可用記憶體 GB，預設 20]

MIN_AVAIL_GB=${1:-20}
if ! [[ "$MIN_AVAIL_GB" =~ ^[0-9]+$ ]]; then
  echo "用法：$0 [最低可用記憶體 GB，整數，預設 20]" >&2
  exit 2
fi

# 記憶體 PSI（some avg300，%）超過這個值代表節點已經在搶記憶體
MAX_MEM_PSI=5

# 在遠端一次讀完，輸出：uptime秒 天 可用GB 總GB 記憶體PSI CPU_PSI load1 核心數
# 可用記憶體用 MemAvailable（含可回收的 cache），不是 MemFree
remote_awk='
  FILENAME == "/proc/uptime"          { up = $1 }
  FILENAME == "/proc/loadavg"         { load1 = $1 }
  FILENAME == "/proc/cpuinfo" && /^processor/ { n++ }
  $1 == "MemTotal:"                   { tot = $2 }
  $1 == "MemAvailable:"               { av = $2 }
  FILENAME ~ /pressure/ && $1 == "some" { split($4, a, "="); psi[FILENAME] = a[2] }
  END {
    printf "%d %.1f %.1f %.0f %.1f %.1f %.1f %d\n", up, up/86400, av/1048576, tot/1048576,
           psi["/proc/pressure/memory"], psi["/proc/pressure/cpu"], load1, n
  }'
remote_files="/proc/uptime /proc/loadavg /proc/cpuinfo /proc/meminfo /proc/pressure/memory /proc/pressure/cpu"

results=$(for i in $(seq 900 999); do
  # 排除 901–905，避免掃到 GUP/GPU/特殊用途節點
  if [ "$i" -ge 901 ] && [ "$i" -le 905 ]; then
    continue
  fi

  host=lxplus${i}.cern.ch

  out=$(timeout 5s ssh -n \
    -o BatchMode=yes \
    -o ConnectTimeout=3 \
    -o ConnectionAttempts=1 \
    -o StrictHostKeyChecking=accept-new \
    "$host" \
    "awk '$remote_awk' $remote_files" \
    2>/dev/null | grep -E '^[0-9]+ ([0-9.]+ ){6}[0-9]+$' | head -1)
  [ -n "$out" ] && echo "$out $host"
done | sort -n)

if [ -z "$results" ]; then
  echo "沒有任何節點回應（檢查 kerberos 票證：klist）" >&2
  exit 1
fi

fmt='{printf "%10d %6.1f %9.1f %7d %9.1f %9.1f %8.1f %5d  %s\n", $1,$2,$3,$4,$5,$6,$7,$8,$9}'
header() { printf '%10s %6s %9s %7s %9s %9s %8s %5s  %s\n' uptime_s days avail_GB tot_GB memPSI% cpuPSI% load1 cores host; }

# 印出完整清單（uptime 由低到高：越上面代表越剛重開機）
echo "=== 節點清單（uptime 由低到高，列出前 20 台，共 $(echo "$results" | wc -l) 台有回應）==="
header
echo "$results" | head -20 | awk "$fmt"

# 建議節點：可用記憶體與記憶體 PSI 都要過門檻，再看 uptime
#   優先：uptime 1h(3600s)–2 天(172800s)，可用記憶體最多的排前面
#   （避開 <1h 可能還在維護窗、也避開太舊快被重開機的）
#   備案：沒有 2 天內的節點時，改列 uptime 最低的幾台
echo
echo "=== 建議 tmux 節點（可用記憶體 ≥ ${MIN_AVAIL_GB} GB、記憶體 PSI < ${MAX_MEM_PSI}%）==="
mem_ok=$(echo "$results" | awk -v m="$MIN_AVAIL_GB" -v p="$MAX_MEM_PSI" '$1 >= 3600 && $3 >= m && $5 < p')
good=$(echo "$mem_ok" | awk 'NF && $1 <= 172800' | sort -k3,3nr | head -3)
if [ -z "$mem_ok" ]; then
  echo "（沒有節點的記憶體過門檻。可降低門檻重跑，例如 $0 10）"
elif [ -n "$good" ]; then
  header
  echo "$good" | awk "$fmt"
else
  echo "（沒有 uptime 2 天內的節點，以下是記憶體過門檻、uptime 最低的 3 台）"
  header
  echo "$mem_ok" | head -3 | awk "$fmt"
fi

# 目前這台，方便對照要不要搬
echo
echo "=== 目前這台 ==="
header
echo "$(awk "$remote_awk" $remote_files) $(hostname -f)" | awk "$fmt"
