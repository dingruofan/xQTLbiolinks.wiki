**Visualilzation** of eQTL, sQTL, gene expression across tissues.

```r
xQTLvisual_eqtl("KIF15")
```

<p align="center">
<img src="https://raw.githubusercontent.com/dingruofan/xQTLbiolinks/master/img/xQTLvisual_eqtl.png" alt="eqtl" height=60% width=60%  />
</p>



```r
 genes <- c("FNDC8", "S100Z", "AQP6", "AMOT", "C3orf38", "FOXL1", "COX11", "FCN3", "DDX58", "CFI", "MS4A18", "NUDT13", "HOXA4", "VSX1")
 xQTLvisual_genesExp(genes, tissueSiteDetail="Lung")
```

<p align="center">
<img src="https://raw.githubusercontent.com/dingruofan/xQTLbiolinks/master/img/xQTLvisual_genesExp.png" alt="plot" height=60% width=60% />
</p>


```R
geneExpTissues <- xQTLvisual_geneExpTissues("TP53", tissues=c("Lung", "Brain","Ovary"))
```

<p align="center">
<img src="https://raw.githubusercontent.com/dingruofan/xQTLbiolinks/master/img/visualization_tissueExp.png" alt="plot" height=70% width=70% />
</p>



```r
geneExpTissues <- xQTLvisual_geneExpTissues("TP53")
```

<p align="center">
<img src="https://raw.githubusercontent.com/dingruofan/xQTLbiolinks/master/img/geneExpTissues.png" alt="plot" height=100% width=100% />
</p>




```r
expEqtl <- xQTLvisual_eqtlExp(variantName="rs78378222", gene ="TP53",
                              tissueSiteDetail="Lung")
```

<p align="center">
<img src="https://raw.githubusercontent.com/dingruofan/xQTLbiolinks/master/img/xQTLvisual_eqtlExp.png" alt="plot" height=35% width=35% />
</p>

```r
expSqtl <- xQTLvisual_sqtlExp(variantName="chr11_66561248_T_C_b38",variantType="variantId",
                              phenotypeId ="chr11:66348070:66353455:clu_8500:ENSG00000255468.6",
                              tissueSiteDetail="Skin - Sun Exposed (Lower leg)")
```

<p align="center">
<img src="https://raw.githubusercontent.com/dingruofan/xQTLbiolinks/master/img/xQTLvisual_sqtlExp.png" alt="plot" height=38% width=38% />
</p>

>LocusZoom plot for **GWAS** dataset:

```R
library(data.table)
gwasDF <- fread("https://gitee.com/stronghoney/exampleData/raw/master/gwasChr6Sub4.txt")
p_all <- xQTLvisual_locusZoom(gwasDF)
p_sub <- xQTLvisual_locusZoom(gwasDF, posRange="chr6:4.7e7-4.8e7", population ="EUR")
cowplot::plot_grid(p_all, p_sub, align = "h", ncol = 2)
```

<p align="center">
<img src="https://raw.githubusercontent.com/dingruofan/xQTLbiolinks/master/img/visualization_locusZoom.png" alt="plot" height=90% width=90% />
</p>

>LocusZoom plot for **eQTL** signals of a gene of interest:

```R
eqtlAsso <- xQTLdownload_eqtlAllAsso("RP11-385F7.1",
                                     tissueSiteDetail = "Brain - Cortex",withB37VariantId=FALSE)
p_all <- xQTLvisual_locusZoom(eqtlAsso[,c("snpId", "chrom", "pos", "pValue")], highlightSnp="rs4711878" )
p_sub <- xQTLvisual_locusZoom(eqtlAsso[,c("snpId", "chrom", "pos", "pValue")], highlightSnp="rs4711878",                                   posRange="chr6:47.3e6-47.9e6")
cowplot::plot_grid(p_all, p_sub, align = "h", ncol = 2)
```

<p align="center">
<img src="https://raw.githubusercontent.com/dingruofan/xQTLbiolinks/master/img/visualization_locusZoom_eQTL1.png" alt="plot" height=90% width=90% />
</p>



```R
library(data.table)
eqtlDF <-fread("https://gitee.com/stronghoney/exampleData/raw/master/eqtl/eqtlAsso1.txt")
gwasDF <-fread("https://gitee.com/stronghoney/exampleData/raw/master/gwas/AD/gwasChr6Sub3.txt")
xQTLvisual_locusCompare( eqtlDF, gwasDF, legend_position="topleft")
```

<p align="center">
<img src="https://raw.githubusercontent.com/dingruofan/xQTLbiolinks/master/img/visualization_locusCompare.png" alt="plot" height=45% width=45% />
</p>

```R
gwasEqtldata <- data.table::fread("https://raw.githubusercontent.com/dingruofan/exampleData/master/gwas/AD/gwasEqtldata.txt")
xQTLvisual_locusCombine(gwasEqtldata, highlightSnp="rs13120565")
```

<p align="center">
<img src="https://raw.githubusercontent.com/dingruofan/xQTLbiolinks/master/img/xQTLvisual_locusCombine.png" alt="plot" height=90% width=90% />
</p>

