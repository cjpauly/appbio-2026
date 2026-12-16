# Evaluating Structural Variants

## Sample 1

![Clean data](images/igv_snapshot1.png)

There are 5 SNPs present, marked by the thin red and green lines.

Two insertions are present around 1,500 bp and 15,000 bp, marked by blue `I`s.

The sample has many small variants, spread evenly through the sample.

This is very good data.

## Sample 2 

![Messy data](images/igv_snapshot2.png)

This data is much messier than sample 1. What I can see, however, is very similar structurally.

Two insertions are present around 1,500 bp and 15,000 bp, marked by blue `I`s, though much harder to see.

## Sample 3

![Tandem duplication](images/igv_snapshot3.png)

Three regions (1-2 kb, 3-4 kb, and 5-6 kb) have higher coverage than the rest of the genome. This may represent an increase in copy number.

Many reads in these regions are green-colored, suggesting this may be due to tandem duplication.

## Sample 4

![Inversion](images/igv_snapshot4.png)

The segment from 4.5-6.5 kb contains many reads colored in teal and dark blue.

Zooming in reveals the teal reads facing right and the dark blue reads facing left, suggesting an inversion.

## Sample 5

![Translocation](images/igv_snapshot5.png)

The segment from 4.5-7.5 kb contains alternating red and green reads.

Red colored reads suggest mates that are farther apart than expected, and green suggests an unusual orientation.

Together, this may represent a translocation.
