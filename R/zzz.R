#' finlabR package
#'
#' @importFrom stats aggregate density setNames sigma
#' @importFrom utils combn head
#' @importFrom shiny req
#' @keywords internal
"_PACKAGE"

utils::globalVariables(c(
  ".", ".data",
  "Asset", "CVaR", "Category", "Cluster", "Corr", "CumVar", "Date",
  "Dim1", "Dim2", "Iteration", "Label", "Loss", "PC", "PC_X", "PC_Y",
  "Pair", "PercRC", "Regime", "Return", "Risk", "RollingCor", "Sharpe",
  "V1", "V2", "Value", "Var1", "Var2", "VarExpl", "Weight",
  "aggregate", "colour", "combn", "corr", "density", "head", "n",
  "n_sim", "price", "r", "req", "ret", "se_price", "setNames", "sigma",
  "sim", "val", "x", "x1", "x2", "y", "y1", "y2"
))
