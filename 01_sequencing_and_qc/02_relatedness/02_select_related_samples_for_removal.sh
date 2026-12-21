#!/usr/bin/env bash
# Select related samples for removal
# Select pairs with PI_HAT > 0.20, the original tie order, the 2,000-iteration limit and the FID = IID convention.

set -e

# Settings
MAX_ITERATIONS=2000  # Iteration limit
INPUT_GENOME="pairwise_ibd.genome"
PI_HAT_THRESHOLD=0.2

# Require unambiguous IID-based matching.
awk 'NR==1 {if ($10!="PI_HAT") exit 1; next}
     ("id"$1 != "id"$2 || "id"$3 != "id"$4) {exit 1}
     END {if (NR==0) exit 1}' "$INPUT_GENOME" || {
    echo "Check the PI_HAT column and FID = IID assumption" >&2
    exit 1
}

# Extract IID pairs with PI_HAT > 0.20.
awk -v threshold=$PI_HAT_THRESHOLD '
  NR>1 && $10 > threshold {
    # Canonical pair order
    if ($2 < $4)
      print $2, $4, $10;
    else
      print $4, $2, $10;
}' $INPUT_GENOME | sort -u > undirected_ibd.txt

# Count incident pairs.
awk '{
  count[$1]++;
  count[$2]++;
} END {
  for (s in count)
    print s, count[s];
}' undirected_ibd.txt | sort -k2,2nr > sorted_connectivity.txt

# Remove one participant per iteration.
cp undirected_ibd.txt remaining_pairs.txt
> to_remove.txt
iteration=0

while [ -s remaining_pairs.txt ] && [ $iteration -lt $MAX_ITERATIONS ]; do
  iteration=$((iteration + 1))

  # Select the participant with the highest remaining degree.
  highest_conn=$(awk '{print $1; print $2}' remaining_pairs.txt | sort | uniq -c | sort -nr | head -1 | awk '{print $2}')

  # Record the exclusion.
  echo "$highest_conn" >> to_remove.txt

  # Remove all incident pairs.
  awk -v remove="$highest_conn" '
    "id"$1 != "id"remove && "id"$2 != "id"remove {print}
  ' remaining_pairs.txt > temp.txt

  mv temp.txt remaining_pairs.txt

  echo "Iteration $iteration: Removed $highest_conn, remaining pairs: $(wc -l < remaining_pairs.txt)"
done

# Check the iteration limit.
if [ -s remaining_pairs.txt ]; then
  echo "Unresolved related pairs after $MAX_ITERATIONS iterations" >&2
  exit 1
fi

# Prepare the PLINK exclusion file for identical FID and IID.
awk '{print $1, $1}' to_remove.txt | sort -u > related_exclusions.tsv

echo "Total samples to remove: $(wc -l < related_exclusions.tsv)"
