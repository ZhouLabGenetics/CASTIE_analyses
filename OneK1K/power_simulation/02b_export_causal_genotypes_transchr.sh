# Merge all chr*.raw into one geno_raw.tsv (FID/IID + SNP dosages)
raw_dir=1_prepared/tmp/raw_by_chr
out=1_prepared/geno_raw_causal_405.tsv

first=$(ls ${raw_dir}/chr*.raw 2>/dev/null | head -n 1)
[ -z "$first" ] && { echo "No .raw files found in ${raw_dir}"; exit 1; }

# Start with first raw file: keep header and all columns
cp "$first" "$out"

# For remaining raw files: append SNP columns (drop first 6 cols)
for f in $(ls ${raw_dir}/chr*.raw 2>/dev/null | tail -n +2); do
  echo "Merging $f"
  # join by IID (col2); keep existing + new SNP columns
  # We assume identical row order across chr files (same donors).
  # Safer version: join by IID using awk maps:
  awk '
    BEGIN{FS=OFS=" "}
    NR==1{
      # header: print existing header + new SNP column names (cols 7..end)
      for (i=7;i<=NF;i++) newh[i]=$i
      next
    }
    { new[$2]=$0 }
    END{ }
  ' "$f" >/dev/null

  # Safe join by IID:
  awk '
    BEGIN{FS=OFS=" "}
    FNR==1{
      # read new header SNP names
      for (i=7;i<=NF;i++) h=(h==""?$i:h OFS $i)
      next
    }
    { add[$2]=substr($0, index($0,$7)) }  # from col7 to end
    END{
      # print header suffix to a temp file
      print h > "/tmp/_hdr_suffix.txt"
    }
  ' "$f"

  # append columns by IID to existing out
  awk '
    BEGIN{FS=OFS=" "}
    FNR==NR{
      if (NR==1) next
      add[$2]=$0
      next
    }
    FNR==1{
      # add header suffix
      getline suf < "/tmp/_hdr_suffix.txt"
      print $0, suf
      next
    }
    {
      iid=$2
      # add[$2] is the entire line; we need cols 7..end from it
      n=split(add[iid], a, FS)
      # build suffix from a[7..n]
      suf=""
      for(i=7;i<=n;i++) suf = (suf=="" ? a[i] : suf OFS a[i])
      print $0, suf
    }
  ' "$f" "$out" > "${out}.tmp" && mv "${out}.tmp" "$out"
done

echo "Wrote: $out"
