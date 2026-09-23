convertHumanSymbol2Mouse <- function(human_symbols) {
  df <- homologene::homologene(human_symbols, inTax = 9606, outTax = 10090)
  mouse_symbols <- df[, "10090"]
  return(mouse_symbols)
}

convertMouseSymbol2Human <- function(mouse_symbols) {
  df <- homologene::homologene(mouse_symbols, inTax = 10090, outTax = 9606)
  human_symbols <- df[, "9606"]
  return(human_symbols)
}