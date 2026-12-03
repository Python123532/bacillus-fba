# GB03 pathway gene check

Date run 2026-12-01
Assembly GCF_000508125.2 (Bacillus velezensis GB03)
Replicon NZ_CP049904.1
Source NCBI Datasets REST API v2alpha, annotation_report endpoint

## Query base

https://api.ncbi.nlm.nih.gov/datasets/v2alpha/genome/accession/GCF_000508125.2/annotation_report?search_text=QUERY

## Results

| file | search_text | symbol | locus_tag | protein | length aa | range | strand | total_count |
|---|---|---|---|---|---|---|---|---|
| 01 | alsS | alsS | V753_RS16700 | WP_007407527.1 | 570 | 3410810-3412522 | minus | 1 |
| 02 | alsR | alsR | V753_RS16705 | WP_007407528.1 | 302 | 3412679-3413587 | plus | 1 |
| 03 | acetolactate+decarboxylase | budA | V753_RS16695 | WP_003151318.1 | 255 | 3409982-3410749 | minus | 1 |
| 04 | 2%2C3-butanediol+dehydrogenase | none | V753_RS03215 | WP_007408876.1 | 346 | 616881-617921 | minus | 1 |

Every search returned exactly one hit, so nothing needed sorting out by hand.

## Screenshots

01_alsS_V753_RS16700.png
02_alsR_V753_RS16705.png
03_budA_V753_RS16695.png
04_bdh_V753_RS03215.png

The URL is visible in the address bar in all four, so you can tell which search
produced which result straight from the image.

budA, alsS and alsR sit right next to each other, running 3409982 to 3413587, in the
order decarboxylase, synthase, regulator. Same layout as the one described in B.
subtilis. The butanediol dehydrogenase is at position 616881, far from the other
three and not part of their block.

## Limits

The dehydrogenase record has no gene name attached. Searching bdhA finds nothing. So
its identification rests on the product description and the protein accession
WP_007408876.1, not on a name match. It is the weakest of the four and worth saying
so out loud.

This only confirms the genes are annotated in the genome. It says nothing about
whether they are switched on, or carrying any flux. It was not used to set any
parameter. The model is still iYO844, which is B. subtilis 168, used unchanged.
