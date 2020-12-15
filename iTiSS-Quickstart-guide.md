# Quickstart guide

# Info
A small test data set is provided alongside the source code found in the `testdata`-folder. The iTiSS binaries should already be downloaded and at best located directly in the `testdata`-folder. This way, the `1_start.bash`-file could be used to execute all commands. Inside this file you also get additional information about each execution.

The data contains cRNA-seq and dRNA-seq runs for the HSV-1 genome only. In this quickstart guide we will show you the possible solutions iTiSS offers to analyse these kinds of data. cRNA-seq produces very noisy data, with reads not only accumulating at the 5'-end of transcripts, but throughout the whole transcript's body. This makes is harder to predict TiSS, but this asymmetry of read distribution patterns can also be used to differentiate between noise and bona-fide TiSS. dRNA-seq only produces reads at the 5'-end of transcripts, which makes it a very clean looking TiSS-profiling technique. However, random fragmentation is still taking place, which needs to be accounted for.

# TiSS prediction

## Preparing the genome
iTiSS needs to know the size of each chromosome of the reference genome the reads were mapped agains. In this case, HSV-1 only has one single "chomosome". The name and the length should be provided in a two-columned `tsv`-file, where the reference name should be in the first column and its length in the second.

An example for the HSV-1 can be found in the file `HSV1.chrom.sizes`, which looks like this:

```
JN555585	152222
```

## Analysing clean data (dRNA-seq)
As mentioned earlier, dRNA-seq is a very "clean" data set, which is why we are going to use the `SPARSE_PEAK` module of iTiSS for detecting peaks. We do this for both replicates individually. We run iTiSS with the following commands:

```
java -cp iTiSS.jar -Xmx12g -Xms4g executables/TiSS -bams data/dRNAseq/dRNA_repA.8hpi.bam -chromSizes HSV1.chrom.sizes -modType SPARSE_PEAK -prefix analysis/drnaseq/Peaks_RepA -rep X -autoparam -plotParams
java -cp iTiSS.jar -Xmx12g -Xms4g executables/TiSS -bams data/dRNAseq/dRNA_repB.8hpi.bam -chromSizes HSV1.chrom.sizes -modType SPARSE_PEAK -prefix analysis/drnaseq/Peaks_RepB -rep X -autoparam -plotParams
```

Let's break these commands down: 

The first part `java -cp iTiSS.jar -Xmx12g -Xms4g executables/TiSS` simply starts iTiSS with a specific amount of memory allocated for it. `-Xmx12g` is the maximum amount of memory available (12 Gb) and `Xms4g` is the initially allocated memory (4 Gb). Feel free to adjust these values. We recommend 12 Gb for big genomes like human, whereas smaller genomes like HSV-1 could get away with only a few Gb.

With the parameter `-bams data/dRNAseq/dRNA_repA.8hpi.bam` we provide the `bam`-file that contains the mapped reads to be analysed.

The parameter `-chromSizes HSV1.chrom.sizes` points iTiSS to the reference genome lengths eluded to earlier.

With `-modType SPARSE_PEAK` we tell iTiSS to use the peak-detection algorithm tuned for finding peaks in "clean" data.

`-prefix analysis/drnaseq/Peaks_RepA` will be the prefix where all the output-files will be located. If the folders do not exist yet, they will be created by iTiSS.

`-rep X` Here we tell iTiSS which of the provided `bam`-files to use and combine. As we only provide a single `bam`-file (which is recommended), only a single `X` should be provided.

`-autoparam -plotParams` tells iTiSS to calculate enrichment-thresholds based on the data itself to differentiate between true positives and false positives.

### Output
The final called peaks are located in the file `[prefix].sparsePeak.tsv`. It containins the strand location in the first column, the position in the second as well as the read count and enrichment values in the following columns. The plot `[prefix].sparsePeakThresholds.pdf` contains a visual representation of the enrichment values for each potential TiSS detected (dots) as well as the cut-off (red line) which needs to be reached for a potential TiSS to be called a true TiSS. The `R-script` file found at `[prefix].plotSparsePeakThresholdData.R` can be used to easily lower or raise the threshold if desired.

## Analysing noisy data (cRNA-seq)
We use the `DENSE_PEAK`-module to predict TiSS in noisy data. The commands to execute iTiSS for the both replicates of the cRNA-seq data are therefore a follows:

```
java -cp iTiSS.jar -Xmx12g -Xms4g executables/TiSS -bams data/cRNAseq/cRNA_repA.8hpi.bam -chromSizes HSV1.chrom.sizes -modType DENSE_PEAK -prefix analysis/crnaseq/Peaks_RepA -rep X -autoparam -plotParams
java -cp iTiSS.jar -Xmx12g -Xms4g executables/TiSS -bams data/cRNAseq/cRNA_repB.8hpi.bam -chromSizes HSV1.chrom.sizes -modType DENSE_PEAK -prefix analysis/crnaseq/Peaks_RepB -rep X -autoparam -plotParams
```

When looking into the output files `[prefix].densePeak.tsv`, one can see that only very few TiSS were called. This is a result of such data being very hard to handle and iTiSS's determination to no provide false positive peaks. But as mentioned earlier, we can use another module of iTiSS to use the asymmetry if read distribution around bona-fide TiSS to differentiate between true and false positives. Consequently, we can allow iTiSS to call potentially false positive peaks in cRNA-seq, which is why we rerun iTiSS with fixed thresholds. In this case a z-Score of at least 2.

```
java -cp iTiSS.jar -Xmx12g -Xms4g executables/TiSS -reads analysis/crnaseq/Peaks_RepABAM2CIT_convertedReads.cit -chromSizes HSV1.chrom.sizes -modType DENSE_PEAK -prefix analysis/crnaseq/Peaks_RepA_adjusted -rep X -zscore 2
java -cp iTiSS.jar -Xmx12g -Xms4g executables/TiSS -reads analysis/crnaseq/Peaks_RepBBAM2CIT_convertedReads.cit -chromSizes HSV1.chrom.sizes -modType DENSE_PEAK -prefix analysis/crnaseq/Peaks_RepB_adjusted -rep X -zscore 2
```

Recognise here, that we replaced the parameters `-autoparam -plotParams` with a fixed `-zscore 2`. Further, we skipped the `-bams` parameter and provided a `CIT`-file via the `-reads` parameter. `CIT` is iTiSS' internal file format used for mapped reads. Each time you run iTiSS on a `bam`-file, it also produces a `CIT`-version of it at `[prefix]BAM2CIT_convertedReads.cit`. In case like here, where we run iTiSS multiple times on the same data, it is recommended to use the `CIT`-files in the consecutive runs to improve performance.

### Prediction of density changes

For the prediction of read density changes, we use the `DENSITY`-module of iTiSS. The command is as follows:

```
java -cp iTiSS.jar -Xmx12g -Xms4g executables/TiSS -reads analysis/crnaseq/Peaks_RepABAM2CIT_convertedReads.cit analysis/crnaseq/Peaks_RepBBAM2CIT_convertedReads.cit -chromSizes HSV1.chrom.sizes -modType DENSITY -prefix analysis/crnaseq/Density -rep XX -autoparam -plotParams
```

Recognise, that we provided both replicates this time and added an additional `X` to the `-rep` parameter. Here, we simply did this to showcase iTiSS ability to combine multiple datasets. iTiSS simply pools all the reads from all provided datasets in this case. This should, however, only be considered if read-pooling of multiple datasets makes sense!

The predicted read density changes can be found in the file `[prefix].density.tsv`.

## Merging of predicted TiSS

iTiSS provides the option to combine TiSS of multiple predictions. This is especially important when multiple modules were executed on the same dataset, like we did for cRNA-seq.

We first combine TiSS by simply pooling all TiSS from the two replicates. Once for dRNA-seq's and once for cRNA-seq's peak detection:

```
java -cp iTiSS.jar -Xmx12g -Xms4g executables/TiSSMerger2 -inTiss analysis/drnaseq/Peaks_RepA.sparsePeak.tsv analysis/drnaseq/Peaks_RepB.sparsePeak.tsv -prefix analysis/merged/drnaseq -minScore 2 -gap 10 -ext 10
java -cp iTiSS.jar -Xmx12g -Xms4g executables/TiSSMerger2 -inTiss analysis/crnaseq/Peaks_RepA_adjusted.densePeak.tsv analysis/crnaseq/Peaks_RepB_adjusted.densePeak.tsv -prefix analysis/merged/crnaseq_peaks -minScore 1
```

The `inTiss` parameter is used to provide files that came out directly from either module of iTiSS.

The `minScore` parameter is a majority count threshold. A TiSS is only considered to be true if it is called by at least `minScore` amount of datasets. In this case, we simply pool all the TiSS, which is why we provide a `minScore` of 1.

Next we want to call a TiSS in cRNA-seq only, if it was found in the peak-detection steal **and** the density-detection module.

```
java -cp iTiSS.jar -Xmx12g -Xms4g executables/TiSSMerger2 -inTiss analysis/crnaseq/Density.density.tsv -inTsr analysis/merged/crnaseq_peaks.tsr -prefix analysis/merged/crnaseq -minScore 2 -gap 1 -ext 1
```

Recognise the parameter `-minScore` set to 2 this time. Further, as we already merged the peaks of cRNA-seq using TiSSMerger in the prior step, which results in a `tsr`-file, we need to provide this file using the `-inTsr` parameter.

The parameters `-gap 1 -ext 1` tells TiSSMerger to extend each TiSS by only 1 base pair in each direction (default is 5). As the density module tends to call bigger TiSS-regions, we do not want to increase this further.

Finally, we combine the predicted TiSS from the merged dRNA-seq `tsr`-file as well as the combined cRNA-seq's `tsr`-file.

```
java -cp iTiSS.jar -Xmx12g -Xms4g executables/TiSSMerger2 -inTsr analysis/merged/drnaseq.tsr analysis/merged/crnaseq.tsr -prefix analysis/merged/TiSS -minScore 1 -gap 10 -ext 10
```

The file `[prefix].tsr` (in this case `analysis/merged/TiSS.tsr`) then contains the final TiSS prediction. The first column contains the reference strand and the second the TiSS-region.