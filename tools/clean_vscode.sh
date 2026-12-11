#!/bin/bash
# clean_vscode.sh — VS Code Remote-SSH 斷線後的清理（lxplus）
#
# 用法：
#   bash ~/clean_vscode.sh            # dry-run：只列出會做什麼
#   bash ~/clean_vscode.sh --apply    # 真的執行
#
# 為什麼需要它：
#   * lxplus 的 Kerberos/AFS 票證約 25h 過期；VS Code server 是非互動 shell 起的，
#     不會自動續票 → 約一天後讀不到 AFS 而斷線。
#   * lxplus 設 KillUserProcesses=yes，斷線時 server 被強制殺掉，常留下裝到一半的
#     cli/servers/Stable-<commit>（例：缺 server/node）或 .staging，重連就卡住。
#   * 舊版寫死 COMMIT=8b640eef...，VS Code 換版（現為 69047191...）後根本刪不到；
#     本版改為清掉 cli/servers/ 下所有版本，下次連線自動重裝（約 1 分鐘）。
#
# 注意：
#   * serverInstallPath 在 /var/tmp（node 本地），只會清「這台」node。
#     要在 VS Code 實際連到的那台跑（Remote-SSH output log 會顯示 hostname）。
#   * extensions、User 設定（.vscode-server/data、extensions）不動。
#   * 殺 process 放在最後：如果你從 VS Code 內建 terminal 執行，terminal 會跟著
#     server 一起被關掉，但前面的清理已經完成。

APPLY=0
[ "$1" = "--apply" ] && APPLY=1

BASE=/var/tmp/$USER/vscode-server            # = settings.json 的 remote.SSH.serverInstallPath
VSCODE_DIR=$BASE/.vscode-server
OLD_HOME_DIR=$HOME/.vscode-server             # 舊的 AFS 安裝位置（agent host 也可能寫到這）

run() {
    if [ $APPLY -eq 1 ]; then echo "+ $*"; "$@"; else echo "[dry-run] $*"; fi
}

echo "== host: $(hostname)   mode: $([ $APPLY -eq 1 ] && echo APPLY || echo DRY-RUN)"

# 1. Kerberos / AFS 票證
echo "== 1. Kerberos/AFS ticket"
if [ $APPLY -eq 1 ]; then
    if kinit -R 2>/dev/null; then
        aklog && echo "   ticket renewed + aklog OK"
    else
        echo "   !! kinit -R 失敗（已超過 renew 期限或沒有票證）→ 請手動執行: kinit && aklog"
    fi
else
    klist -s && echo "   ticket valid (apply 時會 kinit -R && aklog)" \
             || echo "   !! 沒有有效票證 → 請手動執行: kinit && aklog"
fi
klist 2>/dev/null | grep -m1 krbtgt | sed 's/^/   /'

# 2. 清掉已安裝 / 裝到一半的 server（所有 commit）
echo "== 2. servers under $VSCODE_DIR/cli/servers"
if [ -d "$VSCODE_DIR/cli/servers" ]; then
    found=0
    for d in "$VSCODE_DIR"/cli/servers/Stable-* "$VSCODE_DIR"/cli/servers/Insiders-*; do
        [ -e "$d" ] || continue
        found=1
        state="ok"
        case "$d" in
            *.staging) state="staging (未裝完)";;
            *) [ -x "$d/server/node" ] || state="BROKEN (缺 server/node)";;
        esac
        echo "   $(basename "$d")  [$state]"
        run rm -rf "$d"
    done
    [ $found -eq 0 ] && echo "   (none)"
    [ -f "$VSCODE_DIR/cli/servers/lru.json" ] && run rm -f "$VSCODE_DIR/cli/servers/lru.json"
else
    echo "   (此 node 上沒有 $VSCODE_DIR/cli/servers)"
fi

# 3. /tmp 殘留（只動自己的檔案）
echo "== 3. /tmp leftovers owned by $USER"
while IFS= read -r f; do
    run rm -rf "$f"
done < <(find /tmp -maxdepth 1 -user "$USER" \( -name 'code-*' -o -name 'vscode-*' \) 2>/dev/null
         find /tmp -maxdepth 2 -user "$USER" -path '/tmp/.tmp*' -name 'vscode-server-linux-x64.tar.gz' 2>/dev/null)

# 4. 殺掉此 node 上殘留的 VS Code server process（最後做）
#    用路徑比對 args，並排除自己與父 process，避免 pkill -f 誤殺自己。
echo "== 4. VS Code server processes on this node"
#    先把 ps 結果存起來再過濾，否則 awk 自己的參數含路徑會比對到自己。
PSOUT=$(ps -u "$USER" -o pid=,args=)
PIDS=$(echo "$PSOUT" | awk -v a="$BASE" -v b="$OLD_HOME_DIR" -v me="$$" -v pp="$PPID" \
       '($1!=me && $1!=pp) && (index($0,a) || index($0,b)) && !/awk -v a=/ {print $1}')
PIDS=$(for p in $PIDS; do kill -0 "$p" 2>/dev/null && echo "$p"; done)
if [ -n "$PIDS" ]; then
    ps -o pid=,etime=,args= -p $PIDS | cut -c1-150 | sed 's/^/   /'
    run kill $PIDS
else
    echo "   (none)"
fi

echo "== done."
if [ $APPLY -eq 0 ]; then
    echo "   這是 dry-run；確認後執行: bash ~/clean_vscode.sh --apply"
else
    echo "   現在可以在 VS Code 重新連線（server 會自動重裝）。"
fi
exit 0
