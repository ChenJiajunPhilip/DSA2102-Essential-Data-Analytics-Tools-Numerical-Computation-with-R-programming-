# Function to transform a square matrix into upper-Hessenberg form using Householder reflections.
# Input: A square matrix A.
# Output: Upper-Hessenberg matrix (zeros below the first subdiagonal).
hessenberg <- function(A) {
  n <- nrow(A)  # Get the dimension of the square matrix.
  
  # Iterate over columns 1 to n-2. For an n x n matrix, the upper-Hessenberg form
  # requires zeroing elements below the subdiagonal, which affects columns 1 to n-2.
  for (k in 1:(n-2)) {
    # Extract the sub-column below the diagonal in column k (rows k+1 to n).
    # This is the part of the column (below subdiagonal) that we aim to zero out.
    x <- A[(k+1):n, k]

    # Compute the Householder reflection vector v
    v <- x  # Initialize v as a copy of x.
    
    # We have H(x) = [norm(x),0,0,...,0] or H(x) = [-norm(x),0,0,...,0]
    # v = x-H(x) = [x[1]-norm(x), x[2],...,x[n]] or  [x[1]+norm(x), x[2],...,x[n]]
    
    # To avoid cancellation errors and ensure numerical stability, 
    # we take the first entry of v[1] to be x[1]-norm(x) if x[1] is negative 
    # and we take the first entry of v[1] to be x[1]+norm(x) if x[1] is positive
    
    # In other words, we have v[1] = x[1] + sign(x[1]) * norm(x) 
    v[1] <- x[1] + sign(x[1]) * norm(x, type="2")

    # Normalize v to unit length (required for Householder reflection matrix).
    v <- v / norm(v, type="2")

    # Apply the Householder reflection from the left of A
    # This would zero out elements below the subdiagonal in column k.
    
    # The update is: A -> (I - 2vv^T) * A, applied to rows k+1 to n and columns k to n.
    A[(k+1):n, k:n] <- A[(k+1):n, k:n] - 2 * v %*% (t(v) %*% A[(k+1):n, k:n])
    

    # Apply the Householder reflection from the right of A
    # The update is A ->  A * (I - 2vv^T), applied to columns k+1 to n and all rows.
    A[1:n, (k+1):n] <- A[1:n, (k+1):n] - 2 * (A[1:n, (k+1):n] %*% v) %*% t(v)
    
  }
  return(A)  
}

# Test the function with a random 5x5 matrix.
set.seed(1)  # Set seed for reproducibility.
A <- matrix(rnorm(49), 7, 7)  # Generate a random 5x5 matrix.

# Apply Hessenberg transformation
H <- hessenberg(A)
print(H)