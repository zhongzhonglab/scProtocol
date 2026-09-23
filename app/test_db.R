
library(DBI)
library(RSQLite)
library(pool)



so <- qs2::qs_read("example_data/so_v5_raw_test.qs2")
so_filter <- qs2::qs_read("example_data/so_v5_test.qs2")
source("utils/basic_analysis.R")







# 建立连接池
# dbname 参数指定你的 sqlite 文件路径
db_pool <- pool::dbPool(
  drv = RSQLite::SQLite(), 
  dbname = "SQL/scprotocol.sqlite"
)





update_cell_metadata_db(so)
dbGetQuery(db_pool, "SELECT COUNT(*) AS cnt FROM cell_metadata")$cnt
df <- DBI::dbGetQuery(db_pool, "SELECT * FROM cell_metadata")
dim(df)




update_cell_metadata_db(so_filter)
dbGetQuery(db_pool, "SELECT COUNT(*) AS cnt FROM cell_metadata")$cnt
df_filter <- DBI::dbGetQuery(db_pool, "SELECT * FROM cell_metadata")
dim(df_filter)