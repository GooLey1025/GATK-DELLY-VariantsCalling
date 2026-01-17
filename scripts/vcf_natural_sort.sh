#!/usr/bin/env bash
set -euo pipefail

no_rename=false
no_sort=false
tmpdir=""
threads=""
in_vcf=""
out_vcf=""

# Parse arguments
while [[ $# -gt 0 ]]; do
    case $1 in
        --no-rename|-n)
            no_rename=true
            shift
            ;;
        --no-sort|-s)
            no_sort=true
            shift
            ;;
        --tmpdir|-d)
            tmpdir="$2"
            shift 2
            ;;
        --threads|-t)
            threads="$2"
            shift 2
            ;;
        *)
            if [ -z "$in_vcf" ]; then
                in_vcf="$1"
            elif [ -z "$out_vcf" ]; then
                out_vcf="$1"
            else
                echo "Error: Too many arguments" >&2
                exit 1
            fi
            shift
            ;;
    esac
done

if [ -z "$in_vcf" ] || [ -z "$out_vcf" ]; then
    echo "Usage: $0 [--no-rename|-n] [--no-sort|-s] [--tmpdir|-d DIR] [--threads|-t N] <input.vcf[.gz]> <output.vcf[.gz]>" >&2
    exit 1
fi

# Set default tmpdir to ./tmp if not specified
if [ -z "$tmpdir" ]; then
    tmpdir="./tmp"
fi

# Create tmpdir if it doesn't exist
mkdir -p "$tmpdir"
if [ ! -d "$tmpdir" ]; then
    echo "Error: Cannot create tmpdir: $tmpdir" >&2
    exit 1
fi

# Set default threads to CPU core count if not specified
if [ -z "$threads" ]; then
    if command -v nproc >/dev/null 2>&1; then
        threads=$(nproc)
    elif [ -f /proc/cpuinfo ]; then
        threads=$(grep -c ^processor /proc/cpuinfo)
    else
        threads=1
    fi
fi

# Determine output format based on file extension
if [[ "$out_vcf" == *.gz ]]; then
    out_format="-Oz"
else
    out_format="-Ov"
fi

echo "[INFO] Input : $in_vcf"
echo "[INFO] Output: $out_vcf"
echo "[INFO] Tmpdir: $tmpdir"
echo "[INFO] Threads: $threads"
if [ "$no_rename" = true ]; then
    echo "[INFO] Rename: disabled"
fi
if [ "$no_sort" = true ]; then
    echo "[INFO] Sort: disabled"
fi

tmp_all0=$(mktemp "$tmpdir/vcf_all0.XXXXXX")
tmp_header0=$(mktemp "$tmpdir/vcf_header0.XXXXXX")
tmp_body0=$(mktemp "$tmpdir/vcf_body0.XXXXXX")
tmp_contig0=$(mktemp "$tmpdir/vcf_contig0.XXXXXX")
tmp_map=$(mktemp "$tmpdir/vcf_rename_map.XXXXXX")
tmp_renamed=$(mktemp "$tmpdir/vcf_renamed.XXXXXX")
tmp_header1=$(mktemp "$tmpdir/vcf_header1.XXXXXX")
tmp_body1=$(mktemp "$tmpdir/vcf_body1.XXXXXX")
tmp_meta1=$(mktemp "$tmpdir/vcf_meta1.XXXXXX")
tmp_contig1=$(mktemp "$tmpdir/vcf_contig1.XXXXXX")
tmp_chrom1=$(mktemp "$tmpdir/vcf_chrom1.XXXXXX")
tmp_contig_info=$(mktemp "$tmpdir/vcf_contig_info.XXXXXX")
tmp_contig_sorted=$(mktemp "$tmpdir/vcf_contig_sorted.XXXXXX")
tmp_header_new=$(mktemp "$tmpdir/vcf_header_new.XXXXXX")
tmp_unsorted=$(mktemp "$tmpdir/vcf_unsorted.XXXXXX")

cleanup() {
    rm -f "$tmp_all0" "$tmp_header0" "$tmp_body0" "$tmp_contig0" \
          "$tmp_map" "$tmp_renamed" "$tmp_header1" "$tmp_body1" \
          "$tmp_meta1" "$tmp_contig1" "$tmp_chrom1" \
          "$tmp_contig_info" "$tmp_contig_sorted" \
          "$tmp_header_new" "$tmp_unsorted"
}
trap cleanup EXIT

# 1) 读入整个原始 VCF（兼容 .vcf.gz）
if [[ "$in_vcf" == *.gz ]]; then
    zcat "$in_vcf" > "$tmp_all0"
else
    cat "$in_vcf" > "$tmp_all0"
fi

# 2) 拆 header / body
grep '^#'  "$tmp_all0" > "$tmp_header0"
grep -v '^#' "$tmp_all0" > "$tmp_body0" || true

if [ "$no_rename" = false ]; then
    # 3) 提取 contig 行，生成 oldID -> newID 映射
    grep '^##contig=' "$tmp_header0" > "$tmp_contig0" || true

    awk -v OFS="\t" '
        BEGIN{ }
        # 对每一行 ##contig 行
        {
            line = $0
            if (match(line, /ID=([^,>]+)/, a)) {
                old = a[1]
                num = ""

                # 优先匹配 Chr/chr 后面的数字（Chr01, Chr10, chr3 等）
                if (match(old, /[Cc]hr0*([0-9]+)/, b)) {
                    num = b[1]
                } else {
                    # 否则匹配 ID 中最后一个数字串
                    s = old
                    while (match(s, /[0-9]+/, c)) {
                        num = substr(s, RSTART, RLENGTH)
                        s  = substr(s, RSTART + RLENGTH)
                    }
                }

                if (num != "") {
                    new = num      # 只保留数字部分
                } else {
                    new = old      # 没有数字，不重命名
                }

                if (!(old in seen)) {
                    seen[old] = new
                    print old, new
                }
            }
        }
    ' "$tmp_contig0" > "$tmp_map"

    echo "[INFO] Rename map (oldID -> newID):"
    echo "[INFO] You can use --no-rename to skip the renaming process"
    cat "$tmp_map"

    # 4) 先对原始 VCF 做一次重命名（CHROM + header 里的 ID 一起改）
    #    注意这里不压缩，输出为普通 VCF
    bcftools annotate --rename-chrs "$tmp_map" -Ov -o "$tmp_renamed" "$in_vcf" --threads "$threads"

    # 5) 从重命名后的 VCF 再拆 header / body
    grep '^#'  "$tmp_renamed" > "$tmp_header1"
    grep -v '^#' "$tmp_renamed" > "$tmp_body1" || true
else
    # 5) 如果不重命名，直接使用原始 header / body
    cp "$tmp_header0" "$tmp_header1"
    cp "$tmp_body0" "$tmp_body1"
fi

# 6) 把 header 分成 meta / contig / #CHROM
awk '
    /^##contig=/ { print > CON; next }
    /^##/       { print > META; next }
    /^#CHROM/   { print > CHROM; next }
' META="$tmp_meta1" CON="$tmp_contig1" CHROM="$tmp_chrom1" "$tmp_header1"

# 7) 构造排序信息：数字在前按数值排，非数字在后按字母排，同时去重相同 ID 的 contig 行
awk -v OFS="\t" '
    {
        line = $0
        if (match(line, /ID=([^,>]+)/, a)) {
            id = a[1]
            num = ""
            
            # 优先匹配 Chr/chr 后面的数字（Chr01, Chr10, chr3 等）
            if (match(id, /[Cc]hr0*([0-9]+)/, b)) {
                num = b[1]
            } else if (match(id, /^[0-9]+$/)) {
                # 纯数字 ID
                num = id
            } else {
                # 否则匹配 ID 中最后一个数字串
                s = id
                while (match(s, /[0-9]+/, c)) {
                    num = substr(s, RSTART, RLENGTH)
                    s  = substr(s, RSTART + RLENGTH)
                }
            }
            
            # 如果有数字部分，按数字排序
            if (num != "") {
                key1 = 0           # 数字组
                key2 = num + 0     # 数值排序
                key3 = id
            } else {
                key1 = 1           # 非数字组，排在数字后
                key2 = 0
                key3 = id          # 按字母排序
            }
            print key1, key2, id, line
        }
    }
' "$tmp_contig1" > "$tmp_contig_info"

# 8) 按 key1(数字/非数字)、key2(数值)、key3(名字) 排序
sort -k1,1n -k2,2n -k3,3 "$tmp_contig_info" > "$tmp_contig_sorted"

# 9) 生成新的 contig header 块（此时 ID 已经是 newID，直接用 line）
cut -f4- "$tmp_contig_sorted" > "$tmp_contig1"  # 复用 tmp_contig1 存新顺序

# 10) 拼接新的 header：meta -> contig(sorted) -> #CHROM
cat "$tmp_meta1" "$tmp_contig1" "$tmp_chrom1" > "$tmp_header_new"

# 11) 组合 header + body 成新的 VCF（未再排序）
cat "$tmp_header_new" "$tmp_body1" > "$tmp_unsorted"

# 12) 最后用 bcftools sort 按新的 contig 顺序 + POS 排好
if [ "$no_sort" = false ]; then
    bcftools sort "$out_format" -o "$out_vcf" "$tmp_unsorted"
else
    if [[ "$out_vcf" == *.gz ]]; then
        bgzip -c "$tmp_unsorted" -@ "$threads" > "$out_vcf"
    else
        cp "$tmp_unsorted" "$out_vcf"
    fi
fi

echo "[INFO] Done → $out_vcf"