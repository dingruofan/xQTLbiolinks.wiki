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




```r
geneExpTissues <- xQTLvisual_geneExpTissues("TP53",toTissueSite=TRUE)
```

<p align="center">
<img src="https://raw.githubusercontent.com/dingruofan/xQTLbiolinks/master/img/geneExpTissues.png" alt="plot" height=100% width=100% />
</p>




```r
expEqtl <- xQTLvisual_eqtlExp(variantName="rs78378222", gene ="TP53",
                              tissueSiteDetail="Lung")
```

<p align="center">
<img src="https://raw.githubusercontent.com/dingruofan/xQTLbiolinks/master/img/xQTLvisual_eqtlExp.png" alt="plot" height=25% width=25% />
</p>




```r
expSqtl <- xQTLvisual_sqtlExp(variantName="chr11_66561248_T_C_b38",variantType="variantId",
                              phenotypeId ="chr11:66348070:66353455:clu_8500:ENSG00000255468.6",
                              tissueSiteDetail="Skin - Sun Exposed (Lower leg)")
```

<p align="center">
<img src="https://raw.githubusercontent.com/dingruofan/xQTLbiolinks/master/img/xQTLvisual_sqtlExp.png" alt="plot" height=28% width=28% />
</p>