# print, summary and plot work

    Code
      fit
    Output
      <geoseam> 3 regions from 20 places
      Variables: a, b
      Variance explained: 68.2%
      Borders cut: 47.3%, 23.1% of them along seams
      Seam row > 2: strength 2, on 13 of 55 pairs of neighbours
      Region sizes: 5 to 8
      Search: effort 0.01, seed 1

---

    Code
      summary(fit)$regions$.region
    Output
      [1] 1 2 3
      Levels: 1 2 3

