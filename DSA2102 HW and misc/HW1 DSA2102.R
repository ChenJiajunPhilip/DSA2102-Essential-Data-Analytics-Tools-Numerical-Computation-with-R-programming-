solve_banded_system <- function(A, b) {
  n <- length(b)
  # Forward elimination row 2 to n-1
  for (i in 2:(n-1)) {
    # Compute the factor to eliminate the subdiagonal element
    factor_i <- A[i, i-1] / A[i-1, i-1]
    A[i, i-1] <- 0 # Zero out for clarity
    # Update the diagonal element and last column of row i+1
    A[i, i] <- A[i, i]- factor_i * A[i-1, i]
    A[i, n] <- A[i, n]- factor_i * A[i-1, n]
    # Update the right-hand side vector b
    b[i] <- b[i]- factor_i * b[i-1]
    # Same thing for row n
    # Compute the factor to eliminate the subdiagonal element
    factor_n <- A[n, i-1] / A[i-1, i-1]
    A[n, i-1] <- 0 # Zero out for clarity
    # Update column i and last column of the last row
    A[n, i] <- A[n, i]- factor_n * A[i-1, i]
    A[n, n] <- A[n, n]- factor_n * A[i-1, n]
    b[n] <- b[n]- factor_n * b[i-1]
  }
  # Forward elimination for row n
  factor_n <- A[n, n-1] / A[n-1, n-1]
  A[n, n] <- A[n, n]- factor_n * A[n-1, n]
  b[n] <- b[n]- factor_n * b[n-1]
  A[n, n-1] <- 0
  # Back substitution
  x <- numeric(n)
  # Solve for the last variable
  x[n] <- b[n] / A[n, n]
  # Solve for the second last variable
  x[n-1] <- (b[n-1]- A[n-1, n] * x[n]) / A[n-1, n-1]
  # Solve for x[i] using previously computed values
  for (i in (n-2):1) {
    x[i] <- (b[i]- A[i, i+1] * x[i+1]- A[i, n] * x[n]) / A[i, i]
  }
  return(x)
}


# Generate a random banded matrix and vector b
set.seed(1)  # Set seed for reproducibility
n <- 5  # Size of the matrix

# Initialize the banded matrix A
A <- matrix(0, n, n)
for (i in 1:n) {
  A[i, i] <- runif(1, 1, 10)  # Diagonal elements
  if (i < n) {
    A[i, i+1] <- runif(1, 1, 10)  # Superdiagonal elements
    A[i+1, i] <-  runif(1, 1, 10)  # Subdiagonal elements
  }
}
# Set the corner elements for the banded structure
A[n, 1] <-  runif(1, 1, 10)
A[1, n] <-  runif(1, 1, 10)

# Generate a random vector b
b <- runif(n, 1, 10)

# Solve the system
x <- solve_banded_system(A, b)

# Compare with the ground truth
real_sol <- solve(A, b)
paste(c("Solution by our algorithm: ", x), collapse=" ")
paste(c("Solution by built-in solver: ", real_sol), collapse=" ")

# Verify the solution by computing Ax and comparing it to b
Ax <- c(A %*% x)
paste(c("Computed Ax: ", Ax), collapse=" ")
paste(c("Original RHS b: ", b), collapse=" ")

