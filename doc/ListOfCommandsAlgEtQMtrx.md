<pre><b> Print</b>(x::AlgEtQMtrx)</pre>
Prints the matrix.
<pre><b> Universe</b>(x::AlgEtQMtrx) -> AlgEtQ</pre>
Returns the étale algebra to which the entries of the matrix belong.
<pre><b> NumberOfRows</b>(x::AlgEtQMtrx) -> RngIntElt</pre>
Returns the number of rows of the matrix.
<pre><b> NumberOfColumns</b>(x::AlgEtQMtrx) -> RngIntElt</pre>
Returns the number of columns of the matrix.
<pre><b> Components</b>(x::AlgEtQMtrx) -> Tup</pre>
 Returns the tuple of components of $x$. If $x$ is defined over $K=K_1\times\cdots\times K_n$ with each $K_i$ a number field, the $i$-th component is a matrix over $K_i$.
<pre><b> Entries</b>(x::AlgEtQMtrx) -> SeqEnum[SeqEnum[AlgEtQElt]]</pre>
Returns a sequence of sequences containing the entries of the matrix.
<pre><b> Matrix</b>(entries::SeqEnum[SeqEnum[AlgEtQElt]]) -> AlgEtQMtrx</pre>
 Given a sequence of $s$ sequences of $r$ elements of an étale algebra, it returns the corresponding $s\times r$ matrix.
<pre><b> Matrix</b>(s::RngIntElt, r::RngIntElt, Q::SeqEnum[AlgEtQElt]) -> AlgEtQMtrx</pre>
 Given integers $s$ and $r$ and a sequence $Q$ of $s\cdot r$ elements of an étale algebra, it returns the corresponding $s\times r$ matrix, filled row by row.
<pre><b> DiagonalMatrix</b>(Q::SeqEnum[AlgEtQElt]) -> AlgEtQMtrx</pre>
Given a sequence of elements of an étale algebra, it returns the corresponding diagonal matrix.
<pre><b> Rows</b>(x::AlgEtQMtrx) -> SeqEnum[SeqEnum[AlgEtQElt]]</pre>
Returns the sequence of rows.
<pre><b> Columns</b>(x::AlgEtQMtrx) -> SeqEnum[SeqEnum[AlgEtQElt]]</pre>
Returns the sequence of columns.
<pre><b> Transpose</b>(x::AlgEtQMtrx) -> AlgEtQMtrx</pre>
Returns the transpose matrix.
<pre><b> IsSquareMatrix</b>(x::AlgEtQMtrx) -> BoolElt</pre>
Returns whether the matrix is a square matrix.
<pre><b> ScalarMatrix</b>(n::RngIntElt,s::AlgEtQElt) -> AlgEtQMtrx</pre>
 Returns the scalar matrix $sI$, where $I$ is the $n\times n$ identity matrix.
<pre><b> IdentityMatrix</b>(A::AlgEtQ, n::RngIntElt) -> AlgEtQMtrx</pre>
 Returns the $n\times n$ identity matrix over the étale algebra $A$.
<pre><b> ZeroMatrix</b>(A::AlgEtQ, n::RngIntElt) -> AlgEtQMtrx</pre>
 Returns the $n\times n$ zero matrix over the étale algebra $A$.
<pre><b> RandomMatrix</b>(A::AlgEtQ, s::RngIntElt, r::RngIntElt : bd:=3) -> AlgEtQMtrx</pre>
 Returns a random $s\times r$ matrix over the étale algebra $A$, with coefficients bounded by the vararg `bd`.
<pre><b> RandomMatrix</b>(A::AlgEtQ, n::RngIntElt : bd:=3) -> AlgEtQMtrx</pre>
 Returns a random square $n\times n$ matrix over the étale algebra $A$, with coefficients bounded by the vararg `bd`.
<pre><b> IsInvertible</b>(x::AlgEtQMtrx) -> BoolElt,AlgEtQMtrx</pre>
Returns whether the matrix is invertible and, if so, it returns also the inverse.
<pre><b> Rank</b>(x::AlgEtQMtrx) -> RngIntElt</pre>
 Returns the rank of $x$, defined as the minimum of the ranks of its components.
<pre><b> Trace</b>(x::AlgEtQMtrx) -> AlgEtQElt</pre>
 Returns the trace of the square matrix $x$.
<pre><b> Determinant</b>(x::AlgEtQMtrx) -> AlgEtQElt</pre>
 Returns the determinant of the square matrix $x$.
<pre><b> 'eq'</b>(x1::AlgEtQMtrx,x2::AlgEtQMtrx) -> BoolElt</pre>
 Returns whether $x_1=x_2$. Matrices of different sizes are not equal.
<pre><b> Hash</b>(x::AlgEtQMtrx) -> RngIntElt</pre>
Returns a hash value of the matrix, computed from the rational coordinates of its components, so that equal matrices have the same hash value. The value is stored in the attribute HashValue. Magma uses it to build sets, indexed sets and associative arrays of matrices: only matrices with the same hash value are compared with eq. Different matrices might have the same hash value: this only costs an extra comparison.
<pre><b> '+'</b>(x1::AlgEtQMtrx,x2::AlgEtQMtrx) -> AlgEtQMtrx</pre>
 Returns the sum $x_1+x_2$.
<pre><b> '-'</b>(x1::AlgEtQMtrx) -> AlgEtQMtrx</pre>
 Returns $-x_1$.
<pre><b> '-'</b>(x1::AlgEtQMtrx,x2::AlgEtQMtrx) -> AlgEtQMtrx</pre>
 Returns the difference $x_1-x_2$.
<pre><b> '*'</b>(x1::AlgEtQMtrx,x2::AlgEtQMtrx) -> AlgEtQMtrx</pre>
 Returns the product $x_1x_2$.
<pre><b> '*'</b>(x1::.,x2::AlgEtQMtrx) -> AlgEtQMtrx</pre>
 Returns the product $x_1x_2$.
<pre><b> '*'</b>(x1::AlgEtQMtrx,x2::.) -> AlgEtQMtrx</pre>
 Returns the product $x_1x_2$.
<pre><b> '*'</b>(x1::AlgEtQElt,x2::AlgEtQMtrx) -> AlgEtQMtrx</pre>
 Returns the product $x_1x_2$.
<pre><b> '*'</b>(x1::AlgEtQMtrx,x2::AlgEtQElt) -> AlgEtQMtrx</pre>
 Returns the product $x_1x_2$.
<pre><b> '*'</b>(x1::RngIntElt,x2::AlgEtQMtrx) -> AlgEtQMtrx</pre>
 Returns the product $x_1x_2$.
<pre><b> '*'</b>(x1::FldRatElt,x2::AlgEtQMtrx) -> AlgEtQMtrx</pre>
 Returns the product $x_1x_2$.
<pre><b> '*'</b>(x1::AlgEtQMtrx,x2::RngIntElt) -> AlgEtQMtrx</pre>
 Returns the product $x_1x_2$.
<pre><b> '*'</b>(x1::AlgEtQMtrx,x2::FldRatElt) -> AlgEtQMtrx</pre>
 Returns the product $x_1x_2$.
<pre><b> '^'</b>(x::AlgEtQMtrx,n::RngIntElt) -> AlgEtQMtrx</pre>
 Returns $x^n$. If $n$ is negative, then $x$ must be invertible.
<pre><b> '&+'</b>(seq::SeqEnum[AlgEtQMtrx]) -> AlgEtQMtrx</pre>
Given a sequence of AlgEtQMtrx returns the sum of the matrices.
<pre><b> '&*'</b>(seq::SeqEnum[AlgEtQMtrx]) -> AlgEtQMtrx</pre>
Given a sequence of AlgEtQMtrx returns the product of the matrices.
<pre><b> InsertBlock</b>(x::AlgEtQMtrx,y::AlgEtQMtrx,i::RngIntElt,j::RngIntElt) -> AlgEtQMtrx</pre>
 Returns the matrix obtained by inserting the matrix $y$ in $x$ at position $[i,j]$.
<pre><b> Solution</b>(x::AlgEtQMtrx,y::AlgEtQMtrx)->AlgEtQMtrx</pre>
 Returns a solution $V$ of the system $V\cdot x=y$.
