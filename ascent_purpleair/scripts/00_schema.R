# 00_schema.R: print schema and row count of the hourly outdoor parquet (metadata only, read-only)
library(arrow)
f <- "inputs/PurpleAir_EPA/outdoor_with_gee_hourly_UTC.parquet"
r <- ParquetFileReader$create(f)
print(r$GetSchema()); cat("rows:", format(r$num_rows, big.mark=","), " row groups:", r$num_row_groups, "\n")
x <- r$ReadRowGroup(0L)$Slice(0, 5); print(as.data.frame(x))
