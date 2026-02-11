
#
get_bch_weights <- function(lca_model) {
  # 1. Extract Posterior Probabilities
  # The probability of each person belonging to each class
  probs <- lca_model$posterior
  N <- nrow(probs)
  n_classes <- ncol(probs)

  # 2. Extract Predicted ("Hard") Classes
  pred_class <- lca_model$predclass

  # 3. Calculate Classification Error Matrix (D)
  # This matrix represents: "Given we assigned you to Class X,
  # what is the average probability you really belong to Class Y?"
  D <- matrix(0, nrow = n_classes, ncol = n_classes)

  for (k in 1:n_classes) {
    # Find all people assigned to class k
    idx <- which(pred_class == k)

    if (length(idx) > 0) {
      # Average their posterior probabilities
      D[k, ] <- colMeans(probs[idx, , drop = FALSE])
    }
  }

  # 4. Invert the Matrix (The Correction Step)
  # We invert D to find the weights needed to reverse the error
  # try/catch handles cases where the matrix is singular (rare but possible)
  D_inv <- tryCatch(solve(D), error = function(e) {
    stop("BCH Error: The classification matrix is singular.
         This usually means your classes are too similar or empty.
         Try reducing the number of classes.")
  })

  # 5. Calculate Weights for each person
  # We treat the 'hard' assignment as a vector and multiply by D_inv
  # To make this easy in R regression later, we assign the specific weight
  # corresponding to the class they were assigned to.

  # Create a weight matrix (N rows x K classes)
  # This tells us: "If we treat Person i as Class 1, weight them by W[i,1]"
  # But for regression, we usually weight the observation itself.

  # Standard BCH weights approach for regression:
  # We create a specific weight for every person-class combination
  bch_weights <- probs %*% t(D_inv)

  # Clean up column names
  colnames(bch_weights) <- paste0("bch_weight_class", 1:n_classes)

  return(as.data.frame(bch_weights))
}
