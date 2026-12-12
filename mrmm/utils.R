#' Expand the dimensions for items in ... when necessary.
#' Default to be expanded to row vector, unless col_vec = TRUE
#' 
#' @return items being treated.

"to2d" <- function(..., col_vec=FALSE) {
  argv <- list(...)
  vs <- lapply(argv, function(v) {
    if (is.null(dim(v))) {
      if (col_vec) {
        matrix(v, ncol = 1)
      } else {
        matrix(v, nrow = 1)
      }
    } else {
      v
    }
  })
  
  if (length(vs) == 1) { vs <- vs[[1]] }
  
  return(vs)
}


"to3d" <- function(parm) {
  if (is.vector(parm)) { parm = array(parm, dim = c(1,1,length(parm))) }
  
  return(parm)
}





















