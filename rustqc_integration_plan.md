# RustQC Integration Plan

Replace `qualimap` and `preseq` with `rustqc`. Gain RSeQC for free.
Singularity image: `/mnt/beegfs/kimj32/singularity/rustqc_ver.0.2.1.sif`

---

## 1. `bulk_rnaseq_conf/processes.config`

Add before the `withLabel: process_dual` block:

```groovy
withName: rustqc {
    container = "/mnt/beegfs/kimj32/singularity/rustqc_ver.0.2.1.sif"
}
```

---

## 2. `bulk_rnaseq.nf` — samtools_index: add bam_bai emit

RustQC needs the `.bai` alongside the `.bam` for multi-threaded counting.
Add a second emit so both files are staged together.

Replace the `samtools_index` output block:

```groovy
// BEFORE
output:
tuple val(sample_name), path("${sample_name}.Aligned.sortedByCoord.out.bam"), val(is_SE), emit : bam
path("${sample_name}.Aligned.sortedByCoord.out.bam.bai")

// AFTER
output:
tuple val(sample_name), path("${sample_name}.Aligned.sortedByCoord.out.bam"), val(is_SE), emit: bam
tuple val(sample_name), path("${sample_name}.Aligned.sortedByCoord.out.bam"), path("${sample_name}.Aligned.sortedByCoord.out.bam.bai"), val(is_SE), emit: bam_bai
```

---

## 3. `bulk_rnaseq.nf` — Remove preseq process

Delete the entire `preseq` process definition (currently erroring):

```groovy
process preseq {
    ...
}
```

---

## 4. `bulk_rnaseq.nf` — Remove qualimap process

Delete the entire `qualimap` process definition:

```groovy
process qualimap {
    ...
}
```

---

## 5. `bulk_rnaseq.nf` — Add rustqc process

Add after the `samtools_index` process:

```groovy
process rustqc {
    tag "${sample_name}"
    label "memory_medium"

    publishDir "${projectDir}/analysis/rustqc/"

    input:
    tuple val(sample_name), path(bam), path(bai), val(is_SE)

    output:
    path("rustqc_${sample_name}"), emit: rustqc_out

    script:
    def gtf = params.gtf.(params.genome)
    def paired_flag = is_SE ? "" : "--paired"
    """
    rustqc rna ${bam} \
        --gtf ${gtf} \
        ${paired_flag} \
        --stranded reverse \
        --skip-dup-check \
        -t ${task.cpus} \
        -o rustqc_${sample_name}
    """
}
```

Notes:
- `--stranded reverse` matches the existing pipeline convention (`-s 2` in featureCounts, `strand-specific-reverse` in qualimap)
- `--skip-dup-check` bypasses the duplicate-marked BAM requirement (STAR output is not dup-marked; dupRadar analysis is not needed)
- Container is set via `withName: rustqc` in processes.config, not hardcoded here

---

## 6. `bulk_rnaseq.nf` — Update workflow block

Replace:

```groovy
if (params.run_preseq) {
    preseq(samtools_index.out.bam)
}
qualimap(samtools_index.out.bam)
```

With:

```groovy
rustqc(samtools_index.out.bam_bai)
```

Then update `multiqc_input` — replace `qualimap.out.qualimap_out` with `rustqc.out.rustqc_out`:

```groovy
// BEFORE
def multiqc_input = qualimap.out.qualimap_out
    .mix(sortMeRNA.out.sortMeRNA_out)
    ...

// AFTER
def multiqc_input = rustqc.out.rustqc_out
    .mix(sortMeRNA.out.sortMeRNA_out)
    ...
```

---

## 7. `bulk_rnaseq_conf/run.config` (optional cleanup)

Remove the `run_preseq` parameter if it is no longer needed:

```groovy
run_preseq = false   // delete this line
```

---

## Summary of changes

| File | Change |
|---|---|
| `processes.config` | Add `withName: rustqc` container block |
| `bulk_rnaseq.nf` | Add `bam_bai` emit to `samtools_index` |
| `bulk_rnaseq.nf` | Remove `preseq` process |
| `bulk_rnaseq.nf` | Remove `qualimap` process |
| `bulk_rnaseq.nf` | Add `rustqc` process |
| `bulk_rnaseq.nf` | Replace `qualimap`/`preseq` calls with `rustqc` in workflow |
| `bulk_rnaseq.nf` | Update `multiqc_input` to use `rustqc.out.rustqc_out` |
| `run.config` | (optional) Remove `run_preseq` parameter |
