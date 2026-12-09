x = read.table("sim2_progress.tsv", sep = "\t", col.names = c("sc","seed","m","ncs","true_cs","false_cs","conv","lambda","maxlbf_false"))
cat(nrow(x)/4, "jobs\n")
f = function(v) round(mean(v, na.rm = TRUE), 4)
a = aggregate(cbind(true_cs, false_cs, conv, lambda) ~ sc + m, x, f, na.action = na.pass)
a$any_false = aggregate(false_cs ~ sc + m, x, function(v) round(mean(v > 0), 2))$false_cs
a$n = aggregate(seed ~ sc + m, x, length)$seed
print(a[order(a$sc, a$m),], row.names = FALSE)
