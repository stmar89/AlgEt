# Étale algebras
 An `étale algebra` $A$ over a field $K$ is a finite product of finite separable extensions $K_1,\ldots,K_n$ of $K$.
 Typical examples are:
 - $A = K\times K$ where $K$ is a number field.
 - $A = \dfrac{K[x]}{f(x)}$ where $f(x)$ is a polynomial in $K[x]$ with no repeated roots over $\overline{K}$.
 We will refer to the field $K$ as the `prime field` of $A$ and to the fields $K_1,\ldots,K_n$ as the `components` of $A$.
 If $F$ is a finite extension of $K$ such that $K_1,\ldots,K_n$ are all defined as relative extensions of $F$, we call $F$ the `base field` of $A$.
 If $A$ is created from a polynomial $f(x)$, that is, $A = F[x]/(f(x))$, then $f(x)$ is the `defining polynomial` of $A$. The components of $A$ are then the fields defined by the irreducible factors of $f(x)$, so the product of their defining polynomials can differ from $f(x)$ by a non-zero constant factor, for example when $f(x)$ is not monic.
 If $A$ is created from components $K_1,\ldots,K_n$ whose defining polynomials $f_1(x),\ldots,f_n(x) \in F[x]$ are pairwise coprime, then $A$ is isomorphic to the étale algebra $F[x]/(f(x))$ where $f(x) = f_1(x)\cdot \cdots \cdot f_n(x)$, and $f(x)$ is the defining polynomial of $A$.
# Étale algebras over $\mathbb{Q}$
 The type `AlgEtQ` corresponds to étale algebras over the rational field $\mathbb{Q}$.
 An étale algebra over $\mathbb{Q}$ of type `AlgEtQ` can be created using either a sequence of number fields, given as absolute extensions of $\mathbb{Q}$, or a polynomial in $\mathbb{Z}[x]$ or $\mathbb{Q}[x]$ with no repeated complex roots.
 For such an algebra, the base field coincides with the prime field $\mathbb{Q}$.
## Creation
<pre><b> EtaleAlgebra</b>(seq::SeqEnum[FldNum]) -> AlgEtQ</pre>
Given a sequence of number fields which are absolute extensions of the rational field, returns the étale algebra corresponding to the direct product. The number fields with DefiningPolynomial of degree one need to be created with DoLinearExtension set to true. A number field defined by more than one polynomial, such as NumberField([x^2-2,x^2-3] : Abs), is replaced by an isomorphic field defined by one polynomial, computed by SimpleExtension: this field is the component of the algebra, and the elements of the given field can still be coerced into the algebra.
<pre><b> EtaleAlgebra</b>(f::RngUPolElt[RngQZ]) -> AlgEtQ</pre>
 Given a polynomial $f$ with integer or rational coefficients, which is squarefree, that is, with no repeated complex roots, returns the étale algebra $\mathbb{Q}[x]/(f)$, which is the product of the number fields defined by the irreducible factors of $f$. A constant factor of $f$ is ignored: for example, $2x^2+2$ and $x^2+1$ give the same components. The defining polynomial of the output is $f$.
## Attributes
### Components, equality testing and defining polynomial
<pre><b> Components</b>(A::AlgEtQ) -> SeqEnum,SeqEnum,SeqEnum</pre>
 Returns the number fields of which $A$ is a product, together with embeddings and projections.
<pre><b> 'eq'</b>(A1::AlgEtQ,A2::AlgEtQ) -> BoolElt</pre>
Two étale algebras are equal if and only if they are the same object: two algebras created separately, even from the same number fields, are different, and their elements cannot be coerced into each other.
<pre><b> DefiningPolynomial</b>(A::AlgEtQ) -> RngUPolElt</pre>
 Returns the defining polynomial of $A$: the polynomial given to `EtaleAlgebra`, or, if $A$ was created from number fields with distinct defining polynomials, their product.
### Base field and prime field
<pre><b> HasBaseField</b>(A::AlgEtQ) -> BoolElt</pre>
 Returns whether the components of $A$ all have the same base field.
<pre><b> BaseField</b>(A::AlgEtQ) -> FldRat,Map</pre>
 Returns the common base field of the components of $A$, if it exists, together with the diagonal embedding.
<pre><b> PrimeField</b>(A::AlgEtQ) -> FldRat</pre>
Returns the prime field of the étale algebra.
### Dimension
<pre><b> Dimension</b>(A::AlgEtQ)->RngIntElt</pre>
 Returns the dimension of $A$ over the base field, which in this case is $\mathbb{Q}$.
<pre><b> AbsoluteDimension</b>(A::AlgEtQ)->RngIntElt</pre>
 Returns the dimension of $A$ over the prime field.
## Direct products
<pre><b> DirectProduct</b>(seq::SeqEnum[AlgEtQ]) -> AlgEtQ,List,List</pre>
 Given a sequence of étale algebras over $\mathbb{Q}$, returns the direct product, together with lists of inclusions and projections.
## Conversion to a number field
<pre><b> IsNumberField</b>(A::AlgEtQ) -> BoolElt,FldNum,Map</pre>
 Given an étale algebra $A$ over $\mathbb{Q}$, returns whether $A$ is a number field, that is, has only one component. If this is the case, then returns also the number field itself together with an isomorphism from $A$ to the number field.
# Elements of étale algebras over $\mathbb{Q}$
 An element $x$ of an étale algebra $A$ over $\mathbb{Q}$ with components $K_1,\ldots,K_n$ is stored as a tuple of elements of the number fields. Such a tuple is referred to as the `components` of the element.
 Note that $x$ is a `unit` of $A$, that is, an invertible element, if all its components are non-zero. Otherwise, it is a `zero-divisor` of $A$.
 Elements of étale algebras of type `AlgEtQ` have type `AlgEtQElt`.
## Creation
<pre><b> '!'</b>(A::AlgEtQ, x::.) -> AlgEtQElt</pre>
 Let $A$ be an étale algebra over $\mathbb{Q}$ with components $K_1,\ldots,K_n$.
 Elements of $A$ are created using the operator `!` by giving either
 - a sequence, a tuple, or a list containing $n$ elements $x_1,\ldots,x_n$ with each $x_i$ coercible in $K_i$, or
 - an integer or a rational number.
## Attributes
<pre><b> Parent</b>(x::AlgEtQElt) -> AlgEtQ</pre><pre><b> Algebra</b>(x::AlgEtQElt) -> AlgEtQ</pre>
Returns the algebra to which the element belongs.
<pre><b> Components</b>(x::AlgEtQElt) -> Tup</pre>
Returns the components of the element.
## Basis and coordinates
<pre><b> Basis</b>(A::AlgEtQ) -> SeqEnum</pre>
Returns a basis of the algebra over the base field.
<pre><b> AbsoluteBasis</b>(A::AlgEtQ) -> SeqEnum</pre>
Returns a basis of the algebra over the prime field.
<pre><b> '.'</b>(A::AlgEtQ,i::RngIntElt)->AlgEtQElt</pre>
 Returns the $i$-th element of the absolute basis.
<pre><b> AbsoluteCoordinates</b>(x::AlgEtQElt) -> SeqEnum</pre>
Given an element, returns the coordinates relative to the absolute basis of the algebra, which are elements of the prime rational field.
<pre><b> AbsoluteCoordinates</b>(seq::SeqEnum[AlgEtQElt]) -> SeqEnum</pre>
Given a sequence of elements, returns the coordinates relative to the absolute basis of the algebra, which are elements of the prime rational field.
<pre><b> AbsoluteCoordinates</b>(x::AlgEtQElt , basis::SeqEnum[AlgEtQElt]) -> SeqEnum</pre>
Given an element and a basis over the prime field, returns the coordinates of the element with respect to the given basis.
<pre><b> AbsoluteCoordinates</b>(seq::SeqEnum[AlgEtQElt] , basis::SeqEnum[AlgEtQElt]) -> SeqEnum</pre>
Given a sequence of elements and a basis over the prime field, returns a sequence whose entries are the coordinates with respect to the given basis.
<pre><b> RepresentationMatrix</b>(x::AlgEtQElt) -> AlgMatElt</pre><pre><b> AbsoluteRepresentationMatrix</b>(x::AlgEtQElt) -> AlgMatElt</pre>
 Returns the matrix of the multiplication by the element with respect to the absolute basis of the algebra: its $i$-th row contains the absolute coordinates of $x$ times the $i$-th element of the absolute basis. It is block diagonal, with blocks the representation matrices of the components of $x$.
## Special elements
<pre><b> One</b>(A::AlgEtQ) -> AlgEtQElt</pre>
The multiplicative neutral element.
<pre><b> Zero</b>(A::AlgEtQ) -> AlgEtQElt</pre>
The additive neutral element.
<pre><b> Idempotents</b>(A::AlgEtQ) -> SeqEnum</pre>
Returns the idempotents of the étale algebra.
<pre><b> OrthogonalIdempotents</b>(A::AlgEtQ) -> SeqEnum</pre>
Returns the orthogonal idempotent elements of the étale algebra, which are the unit elements of the components.
## Primitive element
 Given an étale algebra $A$ over $\mathbb{Q}$ there exists an element $a\in A$ such that $A = \mathbb{Q}[a]$, that is, every element can be written as a polynomial with rational coefficients in $a$. Such an element is called a `primitive element` of $A$. It is characterized by having a minimal polynomial whose degree equals the absolute dimension of $A$.
 The intrinsic `PrimitiveElement` produces such an element of the étale algebra $A$ using a deterministic procedure which we now describe:
 Let $N$ be the number of components of $A$, each one having primitive element $a_i$. Set $b_1$ = $a_1$. For $i=2,\ldots,N$, set $b_i = a_i+j$ where $j$ is the smallest non-negative integer such that the minimal polynomial of $a_i+j$ is not in the set of minimal polynomials of the elements $b_1,\ldots,b_{i-1}$. The output is the element of $A$ whose components are $b_1,...,b_N$. In particular, if $A$ is a product of number fields with different defining polynomials, then the output is the element of $A$ whose components are the primitive elements of the components.
<pre><b> PrimitiveElement</b>(A::AlgEtQ) -> AlgEtQElt</pre>
 Returns a primitive element of the étale algebra $A$, that is, an element of $A$ whose minimal polynomial over $\mathbb{Q}$ has degree equal to the dimension of $A$ over $\mathbb{Q}$. The output is deterministically computed using the following procedure. Let $N$ be the number of components of $A$, each one having primitive element $a_i$. Set $b_1 = a_1$. For $i=2,\ldots,N$, set $b_i = a_i+j$ where $j$ is the smallest non-negative integer such that the minimal polynomial of $a_i+j$ is not in the set of minimal polynomials of the elements $b_1,\ldots,b_{i-1}$. The output is the element of $A$ whose components are $b_1,\ldots,b_N$. In particular, if $A$ is a product of number fields with different defining polynomials, then the output is the element of $A$ whose components are the primitive elements of the components.
<pre><b> PowerBasis</b>(A::AlgEtQ) -> SeqEnum[AlgEtQElt]</pre>
Returns the basis consisting of powers of the element stored as the primitive element.
## Units and zero divisors
<pre><b> IsUnit</b>(x::AlgEtQElt) -> BoolElt</pre>
Returns whether the element is a unit.
<pre><b> IsZeroDivisor</b>(x::AlgEtQElt) -> BoolElt</pre>
Returns whether the element is a zero-divisor.
## Random elements
<pre><b> Random</b>(A::AlgEtQ , bd::RngIntElt) -> AlgEtQElt</pre><pre><b> Random</b>(A::AlgEtQ : bd:=3) -> AlgEtQElt</pre>
 Returns a random element of the étale algebra $A$: the quotient of two random elements whose absolute coordinates are integers bounded in absolute value by the positive integer `bd`, the denominator being a unit. The absolute coordinates of the output are not bounded by `bd` in general.
<pre><b> RandomUnit</b>(A::AlgEtQ , bd::RngIntElt) -> AlgEtQElt</pre><pre><b> RandomUnit</b>(A::AlgEtQ : bd:=3) -> AlgEtQElt</pre>
 Returns a random unit of the étale algebra $A$: the quotient of two units which are combinations of the powers $1,a,\ldots,a^{n-1}$ of the primitive element $a$ of $A$ ($n$ the dimension of $A$) with integer coefficients bounded in absolute value by the positive integer `bd` (default 3 for the vararg). The coefficients of the output are not bounded by `bd` in general.
## Equality and operations on elements
 Equality testing and operations are performed component-wise, that is, at the level of the components.
<pre><b> 'eq'</b>(x1::AlgEtQElt,x2::AlgEtQElt) -> BoolElt</pre><pre><b> 'eq'</b>(x1::RngIntElt,x2::AlgEtQElt) -> BoolElt</pre><pre><b> 'eq'</b>(x1::FldRatElt,x2::AlgEtQElt) -> BoolElt</pre><pre><b> 'eq'</b>(x1::AlgEtQElt,x2::RngIntElt) -> BoolElt</pre><pre><b> 'eq'</b>(x1::AlgEtQElt,x2::FldRatElt) -> BoolElt</pre>
 True iff $x_1$ equals $x_2$.
<pre><b> Hash</b>(x::AlgEtQElt) -> RngIntElt</pre>
Returns a hash value of the element, computed from its absolute coordinates, so that equal elements have the same hash value. The value is stored in the attribute HashValue. Magma uses it to build sets, indexed sets and associative arrays of elements: only elements with the same hash value are compared with eq. Different elements might have the same hash value: this only costs an extra comparison.
<pre><b> '+'</b>(x1::AlgEtQElt,x2::AlgEtQElt) -> AlgEtQElt</pre><pre><b> '+'</b>(x1::.,x2::AlgEtQElt) -> AlgEtQElt</pre><pre><b> '+'</b>(x1::AlgEtQElt,x2::.) -> AlgEtQElt</pre><pre><b> '+'</b>(x1::RngIntElt,x2::AlgEtQElt) -> AlgEtQElt</pre><pre><b> '+'</b>(x1::FldRatElt,x2::AlgEtQElt) -> AlgEtQElt</pre><pre><b> '+'</b>(x1::AlgEtQElt,x2::RngIntElt) -> AlgEtQElt</pre><pre><b> '+'</b>(x1::AlgEtQElt,x2::FldRatElt) -> AlgEtQElt</pre>
 Sum of $x_1$ and $x_2$.
<pre><b> '-'</b>(x::AlgEtQElt) -> AlgEtQElt</pre>
 Negation of $x$.
<pre><b> '-'</b>(x1::AlgEtQElt,x2::AlgEtQElt) -> AlgEtQElt</pre><pre><b> '-'</b>(x1::.,x2::AlgEtQElt) -> AlgEtQElt</pre><pre><b> '-'</b>(x1::AlgEtQElt,x2::.) -> AlgEtQElt</pre><pre><b> '-'</b>(x1::RngIntElt,x2::AlgEtQElt) -> AlgEtQElt</pre><pre><b> '-'</b>(x1::FldRatElt,x2::AlgEtQElt) -> AlgEtQElt</pre><pre><b> '-'</b>(x1::AlgEtQElt,x2::RngIntElt) -> AlgEtQElt</pre><pre><b> '-'</b>(x1::AlgEtQElt,x2::FldRatElt) -> AlgEtQElt</pre>
 Difference of $x_1$ and $x_2$.
<pre><b> '*'</b>(x1::AlgEtQElt,x2::AlgEtQElt) -> AlgEtQElt</pre><pre><b> '*'</b>(x1::.,x2::AlgEtQElt) -> AlgEtQElt</pre><pre><b> '*'</b>(x1::AlgEtQElt,x2::.) -> AlgEtQElt</pre><pre><b> '*'</b>(x1::RngIntElt,x2::AlgEtQElt) -> AlgEtQElt</pre><pre><b> '*'</b>(x1::FldRatElt,x2::AlgEtQElt) -> AlgEtQElt</pre><pre><b> '*'</b>(x1::AlgEtQElt,x2::RngIntElt) -> AlgEtQElt</pre><pre><b> '*'</b>(x1::AlgEtQElt,x2::FldRatElt) -> AlgEtQElt</pre>
 Product of $x_1$ and $x_2$.
<pre><b> Inverse</b>(x::AlgEtQElt) -> AlgEtQElt</pre>
 Multiplicative inverse of $x$.
<pre><b> '^'</b>(x::AlgEtQElt,n::RngIntElt) -> AlgEtQElt</pre>
 Given an element $x$ and an integer $n$ returns $x^n$.
<pre><b> '/'</b>(x1::AlgEtQElt,x2::AlgEtQElt) -> AlgEtQElt</pre><pre><b> '/'</b>(x1::.,x2::AlgEtQElt) -> AlgEtQElt</pre><pre><b> '/'</b>(x1::AlgEtQElt,x2::.) -> AlgEtQElt</pre><pre><b> '/'</b>(x1::RngIntElt,x2::AlgEtQElt) -> AlgEtQElt</pre><pre><b> '/'</b>(x1::FldRatElt,x2::AlgEtQElt) -> AlgEtQElt</pre><pre><b> '/'</b>(x1::AlgEtQElt,x2::RngIntElt) -> AlgEtQElt</pre><pre><b> '/'</b>(x1::AlgEtQElt,x2::FldRatElt) -> AlgEtQElt</pre>
 Returns the division of an element $x_1$ by the unit $x_2$.
## Operations on sequences of elements
<pre><b> '&+'</b>(seq::SeqEnum[AlgEtQElt]) -> AlgEtQElt</pre>
Returns the sum of the elements of the sequence.
<pre><b> '&*'</b>(seq::SeqEnum[AlgEtQElt]) -> AlgEtQElt</pre>
Returns the product of the elements of the sequence.
<pre><b> _DotProduct</b>(a::SeqEnum[AlgEtQElt], b::SeqEnum[AlgEtQElt]) -> AlgEtQElt</pre><pre><b> _DotProduct</b>(a::SeqEnum[RngQZElt], b::SeqEnum[AlgEtQElt]) -> AlgEtQElt</pre><pre><b> _DotProduct</b>(a::SeqEnum[AlgEtQElt], b::SeqEnum[RngQZElt]) -> AlgEtQElt</pre><pre><b> DotProduct</b>(a::SeqEnum, b::SeqEnum) -> Any</pre>
 Given two sequences of $n$ elements $[a_1,\ldots,a_n]$ and $[b_1,\ldots,b_n]$ returns $\sum_{i=1}^n a_i\cdot b_i$.
## Minimal polynomials and integrality testing
 Given an element $a$ of an étale algebra over $\mathbb{Q}$, the `(absolute) minimal polynomial` is the monic polynomial $f(x)$ in $\mathbb{Q}[x]$ of minimal degree such that $f(a)=0$. It is the least common multiple of the minimal polynomials of the components of $a$.
 An element $a$ is called `integral` if its minimal polynomial is monic and has integer coefficients.
 Relative versions of the minimal polynomial are available, where one can replace the prime field $\mathbb{Q}$ with a number field $F$ that needs to be contained in all the components of the étale algebra.
<pre><b> MinimalPolynomial</b>(x::AlgEtQElt) -> RngUPolElt</pre>
Returns the minimal polynomial of the element over the base field.
<pre><b> MinimalPolynomial</b>(x::AlgEtQElt, F::Fld) -> RngUPolElt</pre>
 Returns the minimal polynomial of the element $x$ over the field $F$.
<pre><b> AbsoluteMinimalPolynomial</b>(x::AlgEtQElt) -> RngUPolElt</pre>
Returns the minimal polynomial of the element over the prime field.
<pre><b> IsIntegral</b>(x::AlgEtQElt) -> BoolElt</pre>
Returns whether the element is integral (over the integers).
<pre><b> Evaluate</b>(f::RngUPolElt,a::AlgEtQElt) -> AlgEtQElt</pre>
 Evaluate the polynomial $f(x)$ at the element $a$. The coefficients of $f$ are integers or rationals, or elements of a field which coerce into every component of the algebra of $a$ (e.g. of a common subfield of the components): then $f$ is evaluated in each component.
## Trace and norm
 Let $A$ be an étale algebra over $\mathbb{Q}$, with components $K_1,\ldots,K_n$.
 We define the `(absolute) trace` on $A$ as the additive map $\mathrm{Tr}_{A/\mathbb{Q}}\colon A\to \mathbb{Q}$ that sends an element $a=(a_1,\ldots,a_n)\in A$ to $\sum_{i=1}^n \mathrm{Tr}_{K_i/\mathbb{Q}}(a_i)$.
 Let $m_a$ be the matrix representing the multiplication-by-$a$ on $A$ with respect to any basis of $A$ over $\mathbb{Q}$. Then $\mathrm{Tr}_{A/\mathbb{Q}}(a)$ equals the trace of $m_a$.
<br> We define the `(absolute) norm` on $A$ as the multiplicative map $\mathrm{N}_{A/\mathbb{Q}}\colon A \to \mathbb{Q}$ that sends a unit $a=(a_1,\ldots,a_n) \in A$ to $\prod_{i=1}^n \mathrm{N}_{K_i/\mathbb{Q}}(a_i)$ and every zero-divisor to $0$.
 Then $\mathrm{N}_{A/\mathbb{Q}}(a)$ equals the determinant of the matrix $m_a$.
<pre><b> Trace</b>(x::AlgEtQElt) -> FldRatElt</pre><pre><b> AbsoluteTrace</b>(x::AlgEtQElt) -> FldRatElt</pre>
Returns the (absolute) trace of the element.
<pre><b> Norm</b>(x::AlgEtQElt) -> FldRatElt</pre><pre><b> AbsoluteNorm</b>(x::AlgEtQElt) -> FldRatElt</pre>
Returns the (absolute) norm of the element.
## Example 1
 ```
 _<x>:=PolynomialRing(Integers());
 f:=(x^8+16)*(x^8+81);
 A:=EtaleAlgebra(f);
 // We compute the `canonical` primitive element, which is the class of the variable x in A.
 a:=PrimitiveElement(A); a;
<br> // The algebra A has two components:
 comps,embeddings,projections:=Components(A);
 K1,K2:=Explode(comps);
 // The unit element of each component corresponds to an orthogonal idempotent of A:
 [ embeddings[1](K1!1),embeddings[2](K2!1) ] eq OrthogonalIdempotents(A);
<br> // We conclude this example by showing the use of DotProduct, which is faster than summing the products:
 N:=10^5;
 elts1:=[ a+i : i in [1..N] ];
 elts2:=[ a-i : i in [1..N] ];
 time s1:=&+[ elts1[i]*elts2[i] : i in [1..N] ];
 time s2:=DotProduct(elts1,elts2);
 s1 eq s2;
 ```
## Example 2
 ```
 //We now consider the étale algebra consisting of two copies of the rational field.
 _<x>:=PolynomialRing(Integers());
 QQ:=NumberField(x-1:DoLinearExtension);
 A:=EtaleAlgebra([QQ,QQ]);
 a:=PrimitiveElement(A); a;
 ```
# Homomorphisms of étale algebras over $\mathbb{Q}$
 Let $A$ be an étale algebra over $\mathbb{Q}$. By a `homomorphism` from $A$ to some $\mathbb{Q}$-algebra, we mean a $\mathbb{Q}$-algebra homomorphism, that is, a $\mathbb{Q}$-linear multiplicative map. It need not be unital: for example, the inclusions returned by `DirectProduct` send the unit of a factor to an idempotent of the product. The intrinsic `Hom` checks multiplicativity and unitality only when asked to.
## Homomorphisms to the complex numbers
 The set of homomorphisms from an étale algebra $A$ to the field of complex numbers consists of the homomorphisms acting as an embedding on a single component and zero on every other component. Such a homomorphism is injective if and only if $A$ has a unique component, that is, is a number field.
<pre><b> HomsToC</b>(A::AlgEtQ : Precision:=_Precision(GetDefaultRealField()))->SeqEnum[Map]</pre>
Returns the sequence of homomorphisms from the étale algebra to the complex field. The precision of the target can be set by the parameter "Precision".
## Homomorphisms between étale algebras over $\mathbb{Q}$
<pre><b> Hom</b>(A::AlgEtQ , B::AlgEtQ , img::SeqEnum[AlgEtQElt] : CheckMultiplicative:=false, CheckUnital:=false, ComputeInverse:=true)->Map</pre>
 Given two étale algebras $A$ and $B$ and a sequence of elements $img$ of $B$, returns the homomorphism defined by sending the AbsoluteBasis of A to $img$. The parameter CheckMultiplicative (default false) determines if the multiplicativity of the defined map is checked, while the parameter CheckUnital (default false) determines whether it is unital. If the parameter ComputeInverse (default true) is true, it checks whether the map is invertible and, if so, it defines also the inverse (by assigning preimages).
<pre><b> DiagonalEmbedding</b>(K::AlgEtQ, V::AlgEtQ)->Map</pre><pre><b> NaturalAction</b>(K::AlgEtQ, V::AlgEtQ)->Map</pre>
 Given an étale algebra $K$ of the form $K_1\times \cdots \times K_n$ and an étale algebra $V$ of the form $K_1^{s_1} \times \cdots \times K_n^{s_n}$, returns the natural component-wise diagonal embedding $K\to V$.
# Orders in étale algebras over $\mathbb{Q}$
 Let $A$ be an étale algebra over $\mathbb{Q}$. An `order` in $A$ is a subring $R$ of $A$ whose underlying additive group is a free abelian group of rank equal to the absolute dimension of $A$.
 Given an order $R$ in $A$, we say that $S$ is an `overorder` of $R$ if $R\subseteq S$.
 In MAGMA, orders have type `AlgEtQOrd`. Elements will always be considered as elements of the algebra.
## Creation
 Whenever we create an order, we populate the attribute `ZBasis`. The attribute `Generators` is populated if the order is created from at most as many generators as the dimension of the algebra, which are then kept; otherwise `Generators` returns the $\mathbb{Z}$-basis.
 The stored $\mathbb{Z}$-basis of a new order (the working one, see `ZBasis`) is LLL-reduced (see `ZBasisLLL`): it is the LLL reduction of the Hermite normal form of the lattice or, when `Order` is given a $\mathbb{Z}$-basis (as many elements as the dimension of the algebra with `Check:=0`, or a square matrix), of this basis, whichever has the smaller entries. A square matrix declared LLL-reduced with the parameter `LLL` (or `Canonical`) is kept as it is. If the order is already known (see the attribute `KnownOrders` below), the known order is returned as it is, with its own stored $\mathbb{Z}$-basis. The complex conjugate of an order (see `ComplexConjugate`) and the orders loaded with `LoadWKICM` keep the conjugate and the saved $\mathbb{Z}$-basis, respectively, as they are.
 The Hermite normal form of the numerators of the coordinates of a $\mathbb{Z}$-basis, divided by their common denominator, uniquely determines the order, and it is used for hashing it (see below).
<pre><b> Order</b>( gens::SeqEnum[AlgEtQElt] : Check:=100 , CheckIsKnownOrder:=true ) -> AlgEtQOrd</pre>
 Returns the order generated as an algebra over $\mathbb{Z}$ by a given sequence of elements. The parameter `Check` (default $100$) determines how many times the program tries to obtain a multiplicatively closed lattice by adding the product of the given generators. If `Check` is $0$ then this step is skipped: the $\mathbb{Z}$-span of the given elements is assumed to be closed under multiplication, which is not verified, and it is returned as an order. The parameter `CheckIsKnownOrder` determines whether the program checks if the order is already known, i.e. in the attribute `KnownOrders` of the algebra. The default value is true. The stored $\mathbb{Z}$-basis is LLL-reduced.
<pre><b> Order</b>(A::AlgEtQ, M::Mtrx, d::RngIntElt : HNF:=false, LLL:=false, Canonical:=false, Check:=100, CheckIsKnownOrder:=true) -> AlgEtQOrd</pre>
 Given an étale algebra $A$, an integer matrix $M$ with as many columns as the absolute dimension of $A$, and a positive integer $d$, returns the order whose underlying lattice is spanned over $\mathbb{Z}$ by the elements whose absolute coordinates are the rows of $\frac{1}{d}M$, which must span a lattice of full rank. The parameter `Check` (default $100$) is as for `Order` of a sequence of elements: if it is positive, the output is the order generated by the lattice as an algebra over $\mathbb{Z}$, computed with at most `Check` steps; if it is $0$, the lattice is assumed to be an order, which is not verified (except at assertion level 2). As for `Order` of a sequence of elements, the stored $\mathbb{Z}$-basis is LLL-reduced (see `ZBasisLLL`): it is the LLL reduction of the rows of $\frac{1}{d}M$, if $M$ is square and the lattice is an order, or of the Hermite normal form, whichever has the smaller entries. The parameters `HNF`, `LLL` and `Canonical` (default false) describe a square $M$, and are not verified: with `HNF:=true`, $M$ is in Hermite normal form (as returned by `HermiteForm`, with integer entries), and the hash of the order is read from it; with `LLL:=true`, its rows are LLL-reduced: they are kept as the stored $\mathbb{Z}$-basis, which `ZBasisLLL` does not reduce again (so `ZBasisMatrix` gives back $M$, divided by the greatest common divisor of $d$ and of the entries of $M$); with `Canonical:=true`, the rows of $\frac{1}{d}M$ are the $\mathbb{Z}$-basis returned by `ZBasisLLLFromHNF`, the LLL reduction of the Hermite normal form (this implies `LLL:=true`). A wrong claim gives wrong results later: for example, a matrix which is not in Hermite normal form gives a wrong hash, with which equality of orders is silently wrong. The parameter `CheckIsKnownOrder` is as for `Order` of a sequence of elements: an order which is already known is returned as it is, with its own stored $\mathbb{Z}$-basis. The generators of the order are its $\mathbb{Z}$-basis.
<pre><b> Order</b>(A::AlgEtQ , orders::Tup) -> AlgEtQOrd</pre>
Given an étale algebra and a tuple of orders in the components of the étale algebra, it generates the direct sum order.
## The attribute `KnownOrders`
 An étale algebra $A$ has an attribute `KnownOrders`, in which all previously constructed orders are stored.
 Whenever the creation intrinsic for orders is called, the program checks if the order has already been constructed. This is done to prevent the creation of the same order multiple times. This check can be turned off with the appropriate parameter.
<pre><b> IsKnownOrder</b>(~R::AlgEtQOrd)</pre>
This procedure checks whether the given order is already in the list of known orders of the parent algebra. If so then it replaces the given order with the stored copy. If not, it is added to the storage.
## Equation orders
 If $a$ is the stored primitive element of $A$, and $a$ is integral, then we refer to the order $\mathbb{Z}[a]$ as the `equation order` of $A$.
<pre><b> EquationOrder</b>(A::AlgEtQ) -> AlgEtQOrd</pre>
Returns the monogenic order of the étale algebra, which depends on the stored primitive element, defined only if the primitive element is integral.
<pre><b> ProductOfEquationOrders</b>(A::AlgEtQ)->AlgEtQOrd</pre>
 Given an étale algebra $A$, returns the order consisting of the product of the equation orders of the number fields, defined only if the primitive elements of the components of degree at least $2$ are integral.
## Maximal order
 If $A$ has components $K_1,\ldots,K_n$ then product $\mathcal{O}_A$ of the ring of integers $\mathcal{O}_{K_i}$ of $K_i$ is an order, which contains every other order of $A$. For this reason, we refer to $\mathcal{O}_A$ as the `maximal order` of $A$.
 Whether an order is maximal is tested by `IsMaximal`.
<pre><b> MaximalOrder</b>(A::AlgEtQ)->AlgEtQOrd</pre>
 Returns the maximal order of the étale algebra $A$. It is the direct sum of the ring of integers of the number fields composing the algebra.
## Main attributes of an order
<pre><b> Algebra</b>(S::AlgEtQOrd) -> AlgEtQ</pre>
Returns the algebra of the order.
<pre><b> ZBasis</b>(S::AlgEtQOrd)->SeqEnum[AlgEtQElt]</pre>
 Returns the stored $\mathbb{Z}$-basis of the order, the working one: it is replaced by `ZBasisLLL`, and also when a smaller $\mathbb{Z}$-basis of the same lattice becomes known (for example its Hermite normal form, computed by `myHash`), see `ReplaceZBasis`. So the coordinates returned by `AbsoluteCoordinates` refer to the $\mathbb{Z}$-basis stored at the time of the call.
<pre><b> Generators</b>(S::AlgEtQOrd)->SeqEnum[AlgEtQElt]</pre>
 Return a set of generators as a $\mathbb{Z}$-algebra of the order.
## Hashing and equality
 Equality of orders is tested with a sequence of integers, returned by `myHash`, which is constructed as follows.
 Let $S$ be an order, let $M$ be the matrix whose rows are the coefficients of a $\mathbb{Z}$-basis of $S$, and let $d$ be the least common denominator of its entries.
 Let $P$ be the upper triangular Hermite normal form of the integer square matrix $d\cdot M$.
 The sequence `myHash(S)` consists of $d$ followed by the entries of the upper triangular part of $P$.
 It does not depend on the choice of the $\mathbb{Z}$-basis, and two orders are equal if and only if they have the same sequence.
 We observed that applying the in-built Hash function to this sequence, while giving a smaller hash, often leads to collisions. For this reason, equality is tested using the whole sequence.
 The intrinsic `Hash` returns an integer computed from this sequence, which is used by Magma to build sets, indexed sets and associative arrays of orders: only orders with the same hash value are compared with `eq`, so collisions only cost an extra comparison.
<pre><b> myHash</b>(S::AlgEtQOrd)->SeqEnum[RngIntElt]</pre>
 Returns the hash of the order $S$: the sequence of integers consisting of $d$ followed by the entries of the upper triangular part of $P$, where $P$ is the upper triangular Hermite normal form of $d\cdot M$, $M$ is the matrix whose rows are the coefficients of a $\mathbb{Z}$-basis of $S$ and $d$ is the least common denominator of its entries. It does not depend on the $\mathbb{Z}$-basis: two orders are equal if and only if their hashes are equal.
<pre><b> Hash</b>(S::AlgEtQOrd) -> RngIntElt</pre>
Returns a hash value of the order, so that equal orders have the same hash value. It is computed from the sequence returned by myHash and it is stored in the attribute HashValue. Magma uses it to build sets, indexed sets and associative arrays of orders: only orders with the same hash value are compared with eq. Different orders might have the same hash value: this only costs an extra comparison.
<pre><b> 'eq'</b>(O1::AlgEtQOrd,O2::AlgEtQOrd)->BoolElt</pre>
Checks equality of orders.
## Inclusion and coordinates
 Inclusion testing of elements, orders and ideals in a fixed order is performed by multiplying by the `inclusion matrix`, returned by `InclusionMatrix`. This matrix, which is stored in an attribute, is the inverse of the matrix with coefficients the $\mathbb{Z}$-basis of the order. If the output of the multiplication has integer coefficients then we have an inclusion.
 The same matrix can be used to obtain the coordinates of a sequence of elements with respect to the $\mathbb{Z}$-basis.
<pre><b> ZBasisMatrix</b>(S::AlgEtQOrd) -> Mtrx, RngIntElt</pre>
 Returns an integer matrix $M$ and a positive integer $d$ such that the rows of $\frac{1}{d}M$ are the absolute coordinates of the elements of the stored $\mathbb{Z}$-basis of the order $S$ (see `ZBasis`), where $d$ is the smallest such integer. So `Order(Algebra(S),M,d)` returns $S$ (see `Order`), and if the stored $\mathbb{Z}$-basis of $S$ is LLL-reduced (see `ZBasisLLL`), `Order(Algebra(S),M,d : LLL, CheckIsKnownOrder:=false)` returns a new order equal to $S$, with the same stored $\mathbb{Z}$-basis.
<pre><b> InclusionMatrix</b>(S::AlgEtQOrd) -> Mtrx</pre>
 Returns the inclusion matrix of the order $S$: the inverse of the matrix whose rows are the absolute coordinates of the elements of the stored $\mathbb{Z}$-basis of $S$ (see `ZBasis`). The absolute coordinates of an element, a row vector, times this matrix are its coordinates with respect to the stored $\mathbb{Z}$-basis (see `AbsoluteCoordinates`): they are integers if and only if the element is in $S$. The matrix is stored, and it refers to the stored $\mathbb{Z}$-basis at the time of the call (see `ReplaceZBasis`).
<pre><b> 'in'</b>(x::AlgEtQElt,O::AlgEtQOrd) -> BoolElt</pre><pre><b> 'in'</b>(x::RngIntElt,O::AlgEtQOrd) -> BoolElt</pre><pre><b> 'in'</b>(x::FldRatElt,O::AlgEtQOrd) -> BoolElt</pre>
Inclusion of an element in the order.
<pre><b> 'subset'</b>(O1 :: AlgEtQOrd, O2 :: AlgEtQOrd) -> BoolElt</pre>
Checks if the first argument is inside the second.
<pre><b> AbsoluteCoordinates</b>(x::AlgEtQElt,S::AlgEtQOrd) -> SeqEnum</pre>
 Given an element $x$ and an order $S$, returns the coordinates of the element with respect to the stored $\mathbb{Z}$-basis of $S$.
<pre><b> AbsoluteCoordinates</b>(seq::SeqEnum[AlgEtQElt],O::AlgEtQOrd) -> SeqEnum</pre>
 Returns the absolute coordinates of a sequence of elements  with respect to the stored $\mathbb{Z}$-basis of the given order.
<pre><b> RepresentationMatrix</b>(x::AlgEtQElt,S::AlgEtQOrd) -> AlgMatElt</pre>
 Given an element $x$ and an order $S$ in the same algebra, returns the matrix of the multiplication by $x$ with respect to the stored $\mathbb{Z}$-basis of $S$: its $i$-th row contains the coordinates of $x$ times the $i$-th element of the $\mathbb{Z}$-basis. It has integer entries if and only if $x$ is in $S$. If the stored $\mathbb{Z}$-basis is replaced (see `ReplaceZBasis`), then the matrix refers to the new one.
## Special and random elements in an order
<pre><b> One</b>(S::AlgEtQOrd)->AlgEtQElt</pre>
Returns the multiplicative unit of the order.
<pre><b> Zero</b>(S::AlgEtQOrd)->AlgEtQElt</pre>
Returns the additive neutral element of the order.
<pre><b> Random</b>(O::AlgEtQOrd , bd::RngIntElt : ZeroDivisorsAllowed:=false ) -> AlgEtQElt</pre>
 Returns a random element of the given order with coefficients with respect to the stored $\mathbb{Z}$-basis bounded by `bd`. One can allow zero-divisors using the parameter `ZeroDivisorsAllowed`, which is set to false by default.
<pre><b> Random</b>(O::AlgEtQOrd : CoeffRange:=3, ZeroDivisorsAllowed:=false ) -> AlgEtQElt</pre>
 Returns a random element of the given order. The coefficients with respect to the stored $\mathbb{Z}$-basis can be bounded by setting the parameter `CoeffRange`. One can allow zero-divisors using the parameter `ZeroDivisorsAllowed`, which is set to false by default.
## Index and discriminant
 The index of an order $T$ is the absolute value of the determinant of the matrix whose rows are the absolute coordinates of a $\mathbb{Z}$-basis of $T$: if $T\subseteq S$ then $[S:T]$ is the index of $T$ divided by the index of $S$.
 The discriminant of an order $S$ is the determinant of the trace form $\mathrm{Tr}_{A/\mathbb{Q}}(z_iz_j)$ on a $\mathbb{Z}$-basis $z_1,\ldots,z_n$ of $S$.
<pre><b> Index</b>(T::AlgEtQOrd) -> FldRatElt</pre>
 Given an order $T$ returns the absolute value of the determinant of the change of basis from a $\mathbb{Z}$-basis of $T$ to the basis of the parent algebra.
<pre><b> Index</b>(S::AlgEtQOrd, T::AlgEtQOrd) -> Any</pre>
 Given two orders $S$ and $T$ returns the ratio of their indices, that is, the rational number `Index(T)/Index(S)`. It is returned as an integer when it is integral. If $T\subseteq S$ the output is the index of the inclusion, that is, it equals $[S:T] = \#(S/T)$.
<pre><b> Discriminant</b>(S::AlgEtQOrd) -> RngIntElt</pre>
 Returns the discriminant of the order $S$, that is, the determinant of the trace form $\mathrm{Tr}_{A/\mathbb{Q}}(z_iz_j)$ on a $\mathbb{Z}$-basis $z_1,\ldots,z_n$ of $S$. It does not depend on the $\mathbb{Z}$-basis. If $T$ is an overorder of $S$ then the discriminant of $S$ is $[T:S]^2$ times the discriminant of $T$.
## Product and intersection of orders
<pre><b> '*'</b>(O1::AlgEtQOrd,O2::AlgEtQOrd)->AlgEtQOrd</pre>
 Returns the order generated by the orders $O_1$ and $O_2$.
<pre><b> 'meet'</b>(O1::AlgEtQOrd,O2::AlgEtQOrd)->AlgEtQOrd</pre>
Returns the order given by the intersection of two given orders.
## Orders which are direct products of orders
<pre><b> IsProductOfOrdersInComponents</b>(O::AlgEtQOrd)->BoolElt, Tup</pre><pre><b> IsProductOfOrders</b>(O::AlgEtQOrd)->BoolElt, Tup</pre>
Returns whether the argument is a product of orders in the components of its parent algebra. If so, it returns also a tuple containing these orders.
<pre><b> IsProductOfOrdersInFactorAlgebras</b>(S::AlgEtQOrd)->BoolElt,SeqEnum[AlgEtQElt]</pre>
 Returns whether the given order is a product of orders living in some factor algebras of the parent algebra. This is equivalent to the order containing some idempotents of the algebra other than $0$ and $1$. If this is the case, it returns also a sequence of $D$ idempotents of the order, linearly independent over $\mathbb{F}_2$ as vectors in the components of the algebra, where $2^D$ is the number of idempotents of the algebra contained in the order.
## Example 3
 ```
 _<x>:=PolynomialRing(Integers());
 // We consider the following three number fields
 K1:=NumberField(x^2-2);
 K2:=NumberField(x^2-3);
 K3:=NumberField(x^2-5);
 // We define the product étale algebra A and the factor algebras B and C consisting of only the first two components and the last one, respectively.
 B:=EtaleAlgebra([K1,K2]);
 C:=EtaleAlgebra([K3]);
 A,embs,projs:=DirectProduct([B,C]);
 // The maximal order of A is the product of the three rings of integers.
 OA:=MaximalOrder(A);
 IsProductOfOrdersInComponents(OA);
 // The equation order of A is not a product in any factor algebra
 EA:=EquationOrder(A);
 IsProductOfOrdersInFactorAlgebras(EA);
 // Now we construct an order that is a product of an order in B and one in C, but does not admit further splittings.
 a:=PrimitiveElement(A);
 e1:=A![1,0,0];
 e2:=A![0,1,1];
 R:=Order([a*e1,a*e2]);
 IsProductOfOrdersInFactorAlgebras(R);
 ```
# Ideals of orders in étale algebras over $\mathbb{Q}$
 Let $R$ be an order in an étale algebra $A$ over $\mathbb{Q}$.
 A `fractional ideal` over $R$, or fractional $R$-ideal, is a sub-$R$-module of $A$ whose underlying additive group is free of rank equal to the absolute dimension of $A$.
 A fractional $R$-ideal is said to be `integral` if $I\subseteq R$.
 Note that every overorder of $R$ is a fractional $R$-ideal.
<br> In MAGMA, fractional ideals have type `AlgEtQIdl`. Elements will always be considered as elements of the algebra.
## Creation
 Whenever we create a fractional ideal, we populate the attribute `Generators` or the attribute `ZBasis`, or both.
 The stored $\mathbb{Z}$-basis of a new fractional ideal (the working one, see `ZBasis`) is not LLL-reduced at its creation, unlike the one of an order. It is the given $\mathbb{Z}$-basis, for `Ideal` of a square matrix with `ZSpan:=true`; or the Hermite normal form of the lattice, for `Ideal` of a matrix in the other cases and for `Ideal` of more generators than the dimension of the algebra; otherwise it is computed from the generators when it is first needed (the products of the generators with the $\mathbb{Z}$-basis of the order, in Hermite normal form if there are at least two generators). The ideals computed by the other intrinsics (sums, products, colon ideals, ...) store the $\mathbb{Z}$-basis which they compute. The intrinsic `ZBasisLLL` replaces the stored $\mathbb{Z}$-basis by an LLL-reduced one, and it is also replaced when a smaller $\mathbb{Z}$-basis of the same lattice becomes known, for example the Hermite normal form computed for the hash: see `ReplaceZBasis`.
<pre><b> Ideal</b>(S::AlgEtQOrd, gens::SeqEnum) -> AlgEtQIdl</pre>
 Given an order $S$ in an étale algebra and a sequence `gens` of elements coercible in the algebra, returns the fractional $S$-ideal generated by `gens`.
<pre><b> Ideal</b>(S::AlgEtQOrd, M::Mtrx, d::RngIntElt : ZSpan:=false, HNF:=false, LLL:=false, Canonical:=false) -> AlgEtQIdl</pre>
 Given an order $S$ in an étale algebra $A$, an integer matrix $M$ with as many columns as the absolute dimension of $A$, and a positive integer $d$, returns the fractional $S$-ideal generated by the elements whose absolute coordinates are the rows of $\frac{1}{d}M$, which must span a lattice of full rank over $S$. With `ZSpan:=true` (default false) the rows are assumed to span the ideal already over $\mathbb{Z}$, that is, their $\mathbb{Z}$-span is assumed to be an $S$-module (and, for a square $M$, to have full rank), which is not verified (except at assertion level 2). Then, if $M$ is square, the rows of $\frac{1}{d}M$ are kept as the stored $\mathbb{Z}$-basis (so `ZBasisMatrix` gives back $M$, divided by the greatest common divisor of $d$ and of the entries of $M$); otherwise (for a longer $M$, or without `ZSpan`) the stored $\mathbb{Z}$-basis is the Hermite normal form of the lattice of the ideal. The parameters `HNF`, `LLL` and `Canonical` (default false) describe a square $M$ with `ZSpan:=true`, and are not verified: with `HNF:=true`, $M$ is in Hermite normal form (as returned by `HermiteForm`), and the hash of the ideal is read from it; with `LLL:=true`, its rows are LLL-reduced, and `ZBasisLLL` does not reduce them again; with `Canonical:=true`, the rows of $\frac{1}{d}M$ are the $\mathbb{Z}$-basis returned by `ZBasisLLLFromHNF`, the LLL reduction of the Hermite normal form (this implies `LLL:=true`). A wrong claim gives wrong results later: for example, a matrix which is not in Hermite normal form gives a wrong hash, with which equality of ideals is silently wrong. The generators of the ideal are its $\mathbb{Z}$-basis.
<pre><b> Ideal</b>(S::AlgEtQOrd, idls::Tup) -> AlgEtQIdl</pre>
 Given an order $S$ which is a product of orders $S_i$ in the number fields generating the parent étale algebra, and a tuple of fractional $S_i$-ideals $I_i$, returns the $S$-ideal corresponding to the direct sum of the $I_i$.
<pre><b> Ideal</b>(S::AlgEtQOrd, gen::Any) -> AlgEtQIdl</pre><pre><b> '*'</b>(S::AlgEtQOrd, gen::AlgEtQElt) -> AlgEtQIdl</pre><pre><b> '*'</b>(gen::AlgEtQElt, S::AlgEtQOrd) -> AlgEtQIdl</pre><pre><b> '*'</b>(S::AlgEtQOrd, gen::RngIntElt) -> AlgEtQIdl</pre><pre><b> '*'</b>(gen::RngIntElt, S::AlgEtQOrd) -> AlgEtQIdl</pre><pre><b> '*'</b>(S::AlgEtQOrd, gen::FldRatElt) -> AlgEtQIdl</pre><pre><b> '*'</b>(gen::FldRatElt, S::AlgEtQOrd) -> AlgEtQIdl</pre>
 Returns the fractional $S$-ideal generated by `gen`.
## Coercion of fractional ideals
 Let $S$ and $T$ be orders in an étale algebra and let $I$ be a fractional $S$-ideal.
 If $T \subseteq S$ then $I$ is naturally also a fractional $T$-ideal.
 Otherwise, one can consider the fractional $T$-ideal $IT$ generated by $I$.
 This is done using the operator `!!`, which first finds out which of these cases applies, by comparing $S$ and $T$.
 When the case is known, the intrinsics `RestrictToSuborder` (for $T \subseteq S$), `ExtendToMaximalOrder`, `ExtendToMultiplicatorRing` and `ExtendToOverorder` (for $S \subseteq T$) return the same ideal as `!!`, without these comparisons.
<pre><b> '!!'</b>(T::AlgEtQOrd,I::AlgEtQIdl) -> AlgEtQIdl</pre>
 Given an order $T$ and a fractional $S$-ideal $I$ for some order $S$ in the same étale algebra of $T$, returns the fractional $T$-ideal $IT$. If $T$ is a subset of $S$, then $IT$ and $I$ coincide as sets.
<pre><b> RestrictToSuborder</b>(I::AlgEtQIdl, T::AlgEtQOrd : Check:=true) -> AlgEtQIdl</pre>
 Given a fractional $S$-ideal $I$ and an order $T \subseteq S$, returns $I$ as a fractional $T$-ideal, as `T!!I` does: the same lattice, with the data of $I$ which depend only on the lattice (its stored $\mathbb{Z}$-basis, hash, index, canonical $\mathbb{Z}$-basis and multiplicator ring). If $T$ is $S$ itself (the same object), $I$ is returned. With `Check:=true` (default) the inclusion $T \subseteq S$ is verified. With `Check:=false` it is assumed, which saves the inclusion test: a wrong claim gives wrong results silently (for example an output which is not a $T$-module).
<pre><b> ExtendToMaximalOrder</b>(I::AlgEtQIdl) -> AlgEtQIdl</pre>
 Given a fractional $S$-ideal $I$, returns the fractional $\mathcal{O}$-ideal $I\mathcal{O}$, where $\mathcal{O}$ is the maximal order of the algebra (computed, if it is not known), as `O!!I` does. The output is stored in $I$: the following calls return it.
<pre><b> ExtendToMultiplicatorRing</b>(I::AlgEtQIdl) -> AlgEtQIdl</pre>
 Given a fractional $S$-ideal $I$ with multiplicator ring $T$, returns $IT$ as a fractional $T$-ideal, as `T!!I` does: it has the same lattice as $I$, and the data of $I$ which depend only on the lattice. The output is stored in $I$: the following calls return it. If $T = S$, $I$ is returned.
<pre><b> ExtendToOverorder</b>(I::AlgEtQIdl, T::AlgEtQOrd : Check:=true) -> AlgEtQIdl</pre>
 Given a fractional $S$-ideal $I$ and an order $T \supseteq S$, returns the fractional $T$-ideal $IT$, as `T!!I` does. If $T = S$, $I$ is returned. With `Check:=true` (default) the inclusion $S \subseteq T$ is verified. With `Check:=false` it is assumed, which saves the inclusion test: a wrong claim gives wrong results silently (for example a $T$-ideal which is not $IT$).
## Attributes
<pre><b> Algebra</b>(I::AlgEtQIdl) -> AlgEtQ</pre>
Returns the étale algebra of the fractional ideal.
<pre><b> Order</b>(I::AlgEtQIdl) -> AlgEtQOrd</pre>
Returns the order of definition of the fractional ideal.
<pre><b> ZBasis</b>(I::AlgEtQIdl)->SeqEnum[AlgEtQElt]</pre>
 Returns a $\mathbb{Z}$-basis of the fractional ideal, the stored working one: it is replaced by `ZBasisLLL`, and also when a smaller $\mathbb{Z}$-basis of the same lattice becomes known (for example its Hermite normal form, computed by `myHash`), see `ReplaceZBasis`. So the coordinates returned by `AbsoluteCoordinates` refer to the $\mathbb{Z}$-basis stored at the time of the call.
<pre><b> Generators</b>(I::AlgEtQIdl) -> SeqEnum[AlgEtQElt]</pre>
Returns a sequence of generators of the fractional ideal over its order of definition.
## Hashing and equality
 Fractional ideals are hashed and compared in the same way as orders: if $M$ is the matrix whose rows are the coefficients of a $\mathbb{Z}$-basis of a fractional ideal $I$, $d$ is the least common denominator of its entries, and $P$ is the upper triangular Hermite normal form of $d\cdot M$, then `myHash(I)` is the sequence of integers consisting of $d$ followed by the entries of the upper triangular part of $P$.
 It does not depend on the choice of the $\mathbb{Z}$-basis, and two fractional ideals (over the same order) are equal if and only if they have the same sequence; equality is tested using the whole sequence.
 The intrinsic `Hash` returns an integer computed from this sequence, which is used by Magma to build sets, indexed sets and associative arrays of fractional ideals: only ideals with the same hash value are compared with `eq`, so collisions only cost an extra comparison.
<pre><b> myHash</b>(I::AlgEtQIdl)->SeqEnum[RngIntElt]</pre>
 Returns the hash of the fractional ideal $I$: the sequence of integers consisting of the least common denominator $e$ of $\frac{1}{d}P$ followed by the entries of the upper triangular part of $e\cdot\frac{1}{d}P$, row by row, where $P$ is the upper triangular Hermite normal form of $d\cdot M$, $M$ is the matrix whose rows are the coefficients of a $\mathbb{Z}$-basis of $I$ and $d$ is the least common denominator of its entries. It does not depend on the $\mathbb{Z}$-basis: two fractional ideals have the same lattice if and only if they have the same sequence. It is stored in the attribute `Hash`.
<pre><b> Hash</b>(I::AlgEtQIdl) -> RngIntElt</pre>
Returns a hash value of the fractional ideal, so that equal ideals have the same hash value. It is computed from the sequence returned by myHash and it is stored in the attribute HashValue. Magma uses it to build sets, indexed sets and associative arrays of ideals: only ideals with the same hash value are compared with eq. Different ideals might have the same hash value: this only costs an extra comparison.
<pre><b> 'eq'</b>(I::AlgEtQIdl , J::AlgEtQIdl ) -> BoolElt</pre><pre><b> 'eq'</b>(I::AlgEtQIdl, S::AlgEtQOrd) -> BoolElt</pre><pre><b> 'eq'</b>(S::AlgEtQOrd,I::AlgEtQIdl) -> BoolElt</pre>
 Equality testing: returns whether two fractional ideals over the same order are equal or, for a fractional ideal $I$ over an order $S$ and the order $S$, whether $I = S$.
## Coordinates with respect to the $\mathbb{Z}$-basis and inclusion
 Inclusion testing of elements, orders and ideals in a given fractional ideal is performed by multiplying by the `inclusion matrix`, returned by `InclusionMatrix`. This matrix, which is stored in an attribute, is the inverse of the matrix with coefficients the $\mathbb{Z}$-basis of the ideal. If the output of the multiplication has integer coefficients then we have an inclusion.
 The same matrix can be used to obtain the coordinates of a sequence of elements with respect to the $\mathbb{Z}$-basis.
<pre><b> ZBasisMatrix</b>(I::AlgEtQIdl) -> Mtrx, RngIntElt</pre>
 Returns an integer matrix $M$ and a positive integer $d$ such that the rows of $\frac{1}{d}M$ are the absolute coordinates of the elements of the stored $\mathbb{Z}$-basis of the fractional ideal $I$ (see `ZBasis`), where $d$ is the smallest such integer. So `Ideal(Order(I),M,d : ZSpan)` returns an ideal equal to $I$, with the same stored $\mathbb{Z}$-basis.
<pre><b> InclusionMatrix</b>(I::AlgEtQIdl) -> Mtrx</pre>
 Returns the inclusion matrix of the fractional ideal $I$: the inverse of the matrix whose rows are the absolute coordinates of the elements of the stored $\mathbb{Z}$-basis of $I$ (see `ZBasis`). The absolute coordinates of an element, a row vector, times this matrix are its coordinates with respect to the stored $\mathbb{Z}$-basis (see `AbsoluteCoordinates`): they are integers if and only if the element is in $I$. The matrix is stored, and it refers to the stored $\mathbb{Z}$-basis at the time of the call (see `ReplaceZBasis`).
<pre><b> AbsoluteCoordinates</b>(x::AlgEtQElt,I::AlgEtQIdl) -> SeqEnum</pre>
 Given an element $x$ and a fractional ideal $I$, returns the coordinates of the element with respect to the stored $\mathbb{Z}$-basis of $I$.
<pre><b> AbsoluteCoordinates</b>(seq::SeqEnum[AlgEtQElt],I::AlgEtQIdl) -> SeqEnum</pre>
 Given a sequence of elements and a fractional ideal $I$, returns the sequence of coordinates of the elements with respect to the stored $\mathbb{Z}$-basis of $I$.
<pre><b> RepresentationMatrix</b>(x::AlgEtQElt,I::AlgEtQIdl) -> AlgMatElt</pre>
 Given an element $x$ and a fractional ideal $I$ in the same algebra, returns the matrix of the multiplication by $x$ with respect to the stored $\mathbb{Z}$-basis of $I$: its $i$-th row contains the coordinates of $x$ times the $i$-th element of the $\mathbb{Z}$-basis. It has integer entries if and only if $x$ is in the multiplicator ring $(I:I)$. If the stored $\mathbb{Z}$-basis is replaced, for example by `ZBasisLLL`, then the matrix refers to the new one.
<pre><b> 'in'</b>(x::AlgEtQElt , I::AlgEtQIdl ) -> BoolElt</pre><pre><b> 'in'</b>(x::RngIntElt , I::AlgEtQIdl ) -> BoolElt</pre><pre><b> 'in'</b>(x::FldRatElt , I::AlgEtQIdl ) -> BoolElt</pre>
Returns whether the element is in the given fractional ideal.
<pre><b> 'subset'</b>(S::AlgEtQOrd,I::AlgEtQIdl) -> BoolElt</pre><pre><b> 'subset'</b>(I::AlgEtQIdl,S::AlgEtQOrd) -> BoolElt</pre><pre><b> 'subset'</b>(I1 :: AlgEtQIdl, I2 :: AlgEtQIdl) -> BoolElt</pre>
Inclusion testing: returns whether the first argument, an order or a fractional ideal, is contained in the second one, for orders and fractional ideals in the same algebra.
## Index
<pre><b> Index</b>(I::AlgEtQIdl) -> FldRatElt</pre>
 Given a fractional ideal $I$ returns the absolute value of the determinant of the change of basis from a $\mathbb{Z}$-basis of $I$ to the basis of the parent algebra.
<pre><b> Index</b>(J::AlgEtQIdl, I::AlgEtQIdl) -> Any</pre>
 Given fractional ideals $J$ and $I$ in the same algebra (possibly over different orders) returns $[J:I] = [J:J \cap I]/[I : J \cap I]$. The output is an integer if the index is integral, and a rational number otherwise.
<pre><b> Index</b>(S::AlgEtQOrd, I::AlgEtQIdl) -> Any</pre>
 Given an order $S$ and a fractional ideal $I$ in the same algebra (over any order) returns $[S:I] = [S:S \cap I]/[I : S \cap I]$. The output is an integer if the index is integral, and a rational number otherwise.
## Special ideals
<pre><b> OneIdeal</b>(S::AlgEtQOrd) -> AlgEtQIdl</pre>
Returns the ideal generated by the multiplicative unit of the given order.
<pre><b> Conductor</b>(O::AlgEtQOrd) ->AlgEtQIdl</pre>
 Computes the conductor of an order $R$, defined as the colon ideal $(R:\mathcal{O})$, where $\mathcal{O}$ is the maximal order of the algebra.
## Operations on ideals
 The set of fractional $R$-ideals is closed under addition, multiplication, intersection and colon ideal.
 More precisely, given two fractional $R$-ideals $I$ and $J$ in the étale algebra $A$, we define
 - $I+J = \{ a + b : a \in I , b\in J \}$,
 - $I*J = \{ a*b : a \in I, b \in J \}$,
 - $I \cap J = \{ c \in A : c \in I \text{ and } c \in J \}$,
 - $(I : J) = \{ c \in A : c\cdot J \subseteq I\}$.
<pre><b> '+'</b>(I::AlgEtQIdl , J::AlgEtQIdl ) -> AlgEtQIdl</pre>
Returns the sum of the two fractional ideals, which must be over the same order.
<pre><b> '*'</b>(I::AlgEtQIdl , J::AlgEtQIdl ) -> AlgEtQIdl</pre>
Returns the product of the two fractional ideals, which must be over the same order.
<pre><b> '*'</b>(I::AlgEtQIdl , x::AlgEtQElt ) -> AlgEtQIdl</pre><pre><b> '*'</b>(x::AlgEtQElt, I::AlgEtQIdl) -> AlgEtQIdl</pre><pre><b> '*'</b>(x::RngIntElt, I::AlgEtQIdl) -> AlgEtQIdl</pre><pre><b> '*'</b>(I::AlgEtQIdl, x::RngIntElt) -> AlgEtQIdl</pre><pre><b> '*'</b>(x::FldRatElt, I::AlgEtQIdl) -> AlgEtQIdl</pre><pre><b> '*'</b>(I::AlgEtQIdl, x::FldRatElt) -> AlgEtQIdl</pre>
 Returns the fractional ideal $x\cdot I$.
<pre><b> '^'</b>(I::AlgEtQIdl, n::RngIntElt) -> AlgEtQIdl</pre>
 Returns the $n$-th power of the fractional ideal.
<pre><b> 'meet'</b>(I::AlgEtQIdl, S::AlgEtQOrd) -> AlgEtQIdl</pre><pre><b> 'meet'</b>(S::AlgEtQOrd,I::AlgEtQIdl) -> AlgEtQIdl</pre>
 Given a fractional ideal $I$ of the order $S$, returns $S \cap I$.
<pre><b> 'meet'</b>(I::AlgEtQIdl, J::AlgEtQIdl) -> AlgEtQIdl</pre>
Given two fractional ideals over the same order, returns their intersection.
<pre><b> ColonIdeal</b>(I::AlgEtQIdl,J::AlgEtQIdl)->AlgEtQIdl</pre>
 Given fractional ideals $I$ and $J$ over the same order returns their colon ideal $(I:J)$.
<pre><b> ColonIdeal</b>(O::AlgEtQOrd,J::AlgEtQIdl)->AlgEtQIdl</pre>
 Given an order $\mathcal{O}$ and a fractional $\mathcal{O}$-ideal $J$, returns $(\mathcal{O}:J)$.
<pre><b> ColonIdeal</b>(I::AlgEtQIdl,O::AlgEtQOrd)->AlgEtQIdl</pre>
 Given a fractional $\mathcal{O}$-ideal $I$ and an order $\mathcal{O}$, returns $(I:\mathcal{O})$.
## Invertibility and multiplicator ring
 Let $I$ be a fractional $R$-ideal.
 The `multiplicator ring` of $I$ is the biggest order $S$ such that $I$ is a fractional $S$-ideal.
 It is easy to verify that the multiplicator ring of $I$ is the overorder $(I:I)$ of $R$.
 We say that $I$ is `invertible` if $I\cdot (R:I) = R$.
 If $I$ is invertible, we say that $(R:I)$ is its `inverse`.
 This definition depends on the order of definition of $I$.
 In fact, if $I$ is invertible then $R=(I:I)$.
 If $R$ is the maximal order of the algebra, then every fractional $R$-ideal is invertible.
<pre><b> IsInvertible</b>(I::AlgEtQIdl) ->BoolElt</pre>
Returns whether the fractional ideal is invertible in its order of definition.
<pre><b> Inverse</b>(I::AlgEtQIdl) ->AlgEtQIdl</pre>
Returns the inverse of an invertible fractional ideal, which must be invertible in its order of definition.
<pre><b> MultiplicatorRing</b>(I::AlgEtQIdl) -> AlgEtQOrd</pre>
Returns the multiplicator ring of the given fractional ideal.
<pre><b> MultiplicatorRing</b>(R::AlgEtQOrd) -> AlgEtQOrd</pre>
Returns the multiplicator ring of the order, that is, the order itself.
<pre><b> '&+'</b>(seq::SeqEnum[AlgEtQIdl])->AlgEtQIdl</pre>
 Returns the sum $I_1+\dots+I_n$ of the fractional ideals $I_1,\dots,I_n$ in the sequence, which must not be empty and must consist of fractional ideals over the same order.
## Random elements
 A random element of a fractional ideal is a combination of the elements of its stored $\mathbb{Z}$-basis with random integer coefficients of bounded absolute value.
<pre><b> Random</b>(I::AlgEtQIdl , bd::RngIntElt : ZeroDivisorsAllowed:=false ) -> AlgEtQElt</pre>
 Returns a random element of the given fractional ideal with coefficients with respect to the stored $\mathbb{Z}$-basis bounded by `bd`. One can allow zero-divisors using the parameter `ZeroDivisorsAllowed`, which is set to false by default.
<pre><b> Random</b>(I::AlgEtQIdl : CoeffRange:=3, ZeroDivisorsAllowed:=false ) -> AlgEtQElt</pre>
 Returns a random element of the given fractional ideal. The coefficients with respect to the stored $\mathbb{Z}$-basis can be bounded by setting the parameter `CoeffRange`. One can allow zero-divisors using the parameter `ZeroDivisorsAllowed`, which is set to false by default.
## Various properties of the ideals
<pre><b> IsProductOfIdeals</b>(I::AlgEtQIdl) -> BoolElt, Tup</pre>
 Returns whether the fractional ideal is a product of ideals in the number fields defining the algebra, that is, whether its order of definition is a product of orders $S_i$ in these number fields. If so, it returns also the tuple of these ideals (over the orders $S_i$); otherwise the second value is the empty tuple.
<pre><b> IsCoprime</b>(I::AlgEtQIdl,J::AlgEtQIdl) -> BoolElt</pre>
 Given two integral ideals $I$ and $J$ over the same order $S$, returns whether $I+J=S$.
<pre><b> IsIntegral</b>(I::AlgEtQIdl) -> BoolElt</pre>
Returns whether the given fractional ideal is integral in its order of definition.
<pre><b> MakeIntegral</b>(I::AlgEtQIdl) -> AlgEtQIdl,RngIntElt</pre>
 Given a fractional $S$-ideal $I$, returns the ideal $d*I$ and the integer $d$, where $d$ is the smallest positive integer such that $d\cdot I$ is integral in $S$. Compare with the intrinsic `SmallRepresentative`.
<pre><b> MinimalInteger</b>(I::AlgEtQIdl) -> RngIntElt</pre>
Returns the smallest positive integer contained in the given fractional ideal, which must be integral.
<pre><b> CoprimeRepresentative</b>(I::AlgEtQIdl,J::AlgEtQIdl : MakeSmall:=false) -> AlgEtQElt,AlgEtQIdl</pre>
 Given an invertible fractional ideal $I$ and an integral ideal $J$, defined over the same order, returns a unit $x$ of the parent algebra such that $x\cdot I$ is an integral fractional ideal coprime with $J$, together with the product $x\cdot I$. The output depends only on $I$ and $J$ (it is not random), and $x$ is a short element of $I^{-1}$, so $x\cdot I$ is small. If $I$ is already integral and coprime with $J$, then $x=1$, unless the vararg `MakeSmall` is set to true: then $x$ is always a short element of $I^{-1}$, so that $x\cdot I$ is small also in this case.
# LLL-reduction of $\mathbb{Z}$-bases
 The intrinsic `ZBasis` returns the stored $\mathbb{Z}$-basis of an order or of a fractional ideal. The stored $\mathbb{Z}$-basis of a new order is LLL-reduced at its creation (see the creation of orders). The one of a new fractional ideal is not: it is the given one, or the Hermite normal form, or it is computed from the generators when it is first needed (see the creation of ideals). Its elements might have large coefficients, making certain operations considerably slower. One can then reduce it with the LLL algorithm to get better coefficients. While this procedure might cost some time, it is often convenient to perform this reduction if the ideal is supposed to be used further: the package does it, for example, for the prime ideals returned by `PrimesAbove` and for the representatives of the weak equivalence classes and of the ideal classes.
 We provide the intrinsic `ZBasisLLL` which is a procedure changing the stored $\mathbb{Z}$-basis to an LLL-reduced one, if this has not been done before.
 The running time of the LLL algorithm grows with the size of the coefficients of the input basis. If the Hermite normal form of the basis has smaller coefficients, which happens for example when the stored basis has very large coefficients but the lattice has small index, then the LLL algorithm is applied to the Hermite normal form instead.
 The output of `ZBasisLLL` depends on the stored $\mathbb{Z}$-basis. The intrinsic `ZBasisLLLFromHNF` returns instead the LLL reduction of the Hermite normal form, which depends only on the lattice.
 The stored $\mathbb{Z}$-basis is also replaced when a smaller $\mathbb{Z}$-basis of the same lattice becomes known, for example the Hermite normal form computed for the hash: see `ReplaceZBasis`.
<pre><b> ZBasisLLL</b>(S::AlgEtQOrd)</pre><pre><b> ZBasisLLL</b>(S::AlgEtQIdl)</pre>
 A procedure that replaces the stored $\mathbb{Z}$-basis with an LLL-reduced one, if this has not been done before.
<pre><b> ZBasisLLLFromHNF</b>(S::AlgEtQOrd) -> SeqEnum[AlgEtQElt]</pre><pre><b> ZBasisLLLFromHNF</b>(S::AlgEtQIdl) -> SeqEnum[AlgEtQElt]</pre>
 Returns the LLL reduction of the Hermite normal form of the order (or of the fractional ideal): a $\mathbb{Z}$-basis which depends only on the lattice, and not on the stored $\mathbb{Z}$-basis. It is computed once and stored. If it is smaller than the stored $\mathbb{Z}$-basis, it replaces it, see `ReplaceZBasis`.
<pre><b> ReplaceZBasis</b>(S::AlgEtQOrd, zb::SeqEnum[AlgEtQElt] : Force:=false)</pre><pre><b> ReplaceZBasis</b>(S::AlgEtQIdl, zb::SeqEnum[AlgEtQElt] : Force:=false)</pre>
 Replaces the stored $\mathbb{Z}$-basis of $S$ with the given $\mathbb{Z}$-basis `zb` of the same lattice, if it is smaller: if the integer matrix of its coordinates (multiplied by their common denominator) has at most $3/4$ of the bits of the one of the stored $\mathbb{Z}$-basis. With `Force:=true` it is always replaced. The stored $\mathbb{Z}$-basis of orders, ideals and modules is replaced only in this way (also by the package itself, e.g. when the Hermite normal form is computed for the hash, and by `ZBasisLLL`): with `SetVerbose("ZBasis",1)` every replacement which is not forced is printed.
<pre><b> ShortElementModulo</b>(x::AlgEtQElt, J::AlgEtQIdl : Canonical:=false) -> AlgEtQElt</pre>
 Given an element $x$ and a fractional ideal $J$ in the same algebra, returns an element of $x+J$ with small coordinates. It is obtained by subtracting from $x$ the element of $J$ whose coordinates with respect to the stored $\mathbb{Z}$-basis of $J$ are the coordinates of $x$ rounded to the nearest integers. The stored $\mathbb{Z}$-basis of $J$ is first replaced by an LLL-reduced one, see `ZBasisLLL`. With the vararg `Canonical:=true` (default `false`) the $\mathbb{Z}$-basis `ZBasisLLLFromHNF(J)` is used instead, which depends only on $J$: then the output depends only on $x+J$, and not on the stored $\mathbb{Z}$-basis of $J$. In both cases the output depends only on the class of $x$ modulo $J$ (given the $\mathbb{Z}$-basis), and it is $0$ if and only if $x$ is in $J$.
# Short Elements
 Let $I$ be a fractional ideal in an étale algebra $A$ over $\mathbb{Q}$.
 LLL-reducing a $\mathbb{Z}$-basis of $I$, written in the coordinates of the absolute basis of $A$, and then picking an element with small coefficients with respect to the reduced basis, produces elements of $I$ with small coefficients with respect to the absolute basis of $A$.
<pre><b> ShortElement</b>(I::AlgEtQIdl) ->AlgEtQElt</pre>
 Given a fractional ideal $I$, returns a non-zero-divisor in $I$ with small coefficients (in the LLL sense). This is achieved by picking, among the non-zero-divisors in an LLL-reduced $\mathbb{Z}$-basis of $I$ (in the absolute coordinates), one whose norm has the smallest absolute value. If all the elements of this basis are zero-divisors, then the first combination of them with small coefficients, in a fixed order, which is not a zero-divisor is returned: the output is not random. If the stored ZBasis is not LLL-reduced, it will be changed to an LLL-reduced one.
<pre><b> SmallRepresentative</b>(I::AlgEtQIdl) ->AlgEtQIdl,AlgEtQElt</pre>
 Given a fractional $R$-ideal $I$, returns the fractional $R$-ideal $aI$, and the element $a$, where $a$ is a non-zero-divisor chosen such that $aI \subseteq R$, and the cardinality of $R/aI$ is small. More precisely, $a$ is the output of `ShortElement` when applied to $(R:I)$. Note that if $I$ is invertible then $R/aI$ is isomorphic to $(R:I)/aR$.
# Two-generating set
<pre><b> TwoGeneratingSet</b>(I::AlgEtQIdl : Short:=false)</pre>
 A procedure that given an invertible fractional ideal $I$, stores in the attribute `Generators` of $I$ one or two elements of $I$ generating $I$. If $I$ has at most two generators, they are kept as they are (they might be zero-divisors), unless the vararg `Short` is set to true. Otherwise, the first one is `ShortElement(I)`, a non-zero-divisor, and the second one is chosen by a deterministic process, short modulo the first one: the output does not depend on the random state. With `Short`, the generators are computed in this way also when $I$ has at most two generators, which can be big also when $I$ is small (for example $x a$ and $x b$ for $I = x(a,b)$).
# Chinese remainder theorem
 Let $I$ and $J$ be integral fractional ideals over the same order $S$ in an étale algebra.
 Assume that $I$ and $J$ are coprime, that is, $I+J=S$.
 Then $I \cap J = I\cdot J$ and we have a canonical $S$-linear isomorphism
 ```math
 \frac{S}{I \cap J} \simeq \frac{S}{I} \times \frac{S}{J}.
 ```
<pre><b> ChineseRemainderTheorem</b>(I::AlgEtQIdl,J::AlgEtQIdl,a::AlgEtQElt,b::AlgEtQElt)-> AlgEtQElt</pre>
 Given two integral fractional $S$-ideals $I$ and $J$ which are coprime, two elements $a,b \in S$, returns $e$ such that $(e-a) \in I$ and $(e-b) \in J$.
<pre><b> ChineseRemainderTheorem</b>(Is::SeqEnum[AlgEtQIdl],as::SeqEnum[AlgEtQElt])-> AlgEtQElt</pre>
 Given a sequence `Is` of integral fractional $S$-ideals, pairwise coprime, and a sequence `as` of elements of $S$, it returns an element $e$ such that, for every index $i$, if $a$ is the $i$-th element of `as` and $I$ is the $i$-th ideal of `Is` then $e-a \in I$.
<pre><b> ChineseRemainderTheoremFunctions</b>(Is::SeqEnum[AlgEtQIdl])-> UserProgram,UserProgram</pre>
 Given a sequence `Is` of $N$ integral fractional $S$-ideals $I_1,\ldots,I_N$, pairwise coprime, returns a function $S \to S^N$ representing the natural isomorphism $S/I \to \frac{S}{I_1}\times \cdots \times \frac{S}{I_N}$, where $I=\prod_i I_i$, and a function $S^N \to S$ representing the inverse. They are functions (of type `UserProgram`), not maps: they are applied as `f(x)`, not as `x@f`. The first one sends an element to a sequence of $N$ elements of $S$, and the second one sends a sequence of $N$ elements of $S$ to an element of $S$.
# Primes, factorization and completions
## Primes
 Let $S$ be an order in an étale algebra $A$. A `prime` of $S$ is a maximal ideal of $S$, that is, an integral fractional ideal $\mathfrak{p}$ such that $S/\mathfrak{p}$ is a field.
 It is well-known that a prime $\mathfrak{p}$ of $S$ is invertible if and only if $\mathfrak{p}$ does not contain the conductor of $S$. Such primes are also called `regular`. A prime which is non-invertible is also called `singular`.
 In particular, there are only finitely many singular primes.
 The primes of an order $S$ above a rational prime $p$ are computed from the finite $\mathbb{F}_p$-algebra $S/pS$, without computing the maximal order, unless $S$ is known to be maximal: see Remark 5.8 of T. Hofmann, C. Sircana, "On the computation of overorders", Int. J. Number Theory 16 (2020).
<pre><b> IsPrime</b>(I::AlgEtQIdl) -> BoolElt</pre><pre><b> IsMaximal</b>(I::AlgEtQIdl) -> BoolElt</pre><pre><b> IsMaximalIdeal</b>(I::AlgEtQIdl) -> BoolElt</pre>
Returns whether the given integral fractional ideal is a prime of its order of definition.
<pre><b> PrimesAboveRationalPrime</b>(S::AlgEtQOrd, p::RngIntElt) -> SeqEnum[AlgEtQIdl]</pre>
 Given an order $S$ and a rational prime $p$, returns the primes of $S$ above $p$, that is, the maximal ideals of $S$ containing $p$. If $S$ is known to be maximal, they come from the factorization of $p$ in the components of the algebra, with their ramification indices and inertia degrees; otherwise from the $\mathbb{F}_p$-algebra $S/pS$, without computing the maximal order. They are computed once and stored in $S$. The $\mathbb{Z}$-bases of the primes are not LLL-reduced, and the order of the sequence can change once $S$ becomes known to be maximal.
<pre><b> PrimeBelow</b>(S::AlgEtQOrd, P::AlgEtQIdl) -> AlgEtQIdl</pre>
 Given an order $S$ and a prime $P$ of an order $T$ containing $S$, returns the prime $S \cap P$ of $S$ below $P$. The output is stored in $S$: asking again for the same prime returns the same ideal, with all its attributes.
<pre><b> PrimesAbove</b>(I::AlgEtQIdl) -> SeqEnum[AlgEtQIdl]</pre>
 Given an integral fractional $S$-ideal $I$, returns the sequence of primes of $S$ containing $I$.
<pre><b> PlacesAboveRationalPrime</b>(E::AlgEtQ,p::RngIntElt)->SeqEnum[AlgEtQIdl]</pre>
Given an étale algebra and a rational prime, returns the primes of the maximal order of the algebra containing the rational prime.
## Singular primes and maximality of orders
 The singular primes of an order $S$ are its non-invertible primes, that is, the primes of $S$ containing the conductor of $S$. The order $S$ is the maximal order if and only if it has no singular primes.
<pre><b> SingularPrimes</b>(R::AlgEtQOrd) -> SeqEnum[AlgEtQIdl]</pre><pre><b> NonInvertiblePrimes</b>(R::AlgEtQOrd) -> SeqEnum[AlgEtQIdl]</pre>
Returns the non-invertible primes of the order.
<pre><b> IsMaximal</b>(S::AlgEtQOrd) -> BoolElt</pre>
 Returns whether the given order is the maximal order of the étale algebra. If the maximal order is not known, it is not computed: an order is maximal if and only if it has no singular primes, which are tested from the F_p-algebras $S/pS$ (see `SingularPrimes`). If the order is maximal, it is stored as the maximal order of the algebra.
## Factorization
 Every integral fractional $S$-ideal which is coprime to the conductor of $S$ can be written as a product of invertible primes of $S$.
 This factorization is unique up to permutation of the factors.
<br> Consider the decomposition $K_1\times \cdots \times K_n$ of $A$ into the direct product of its components.
 Then every prime $\mathfrak{P}$ of the maximal order $\mathcal{O}_A$ of $A$ is generated by a maximal ideal in exactly one component and by $1$ in every other component.
 It follows that the factorization problem for fractional ideals over the maximal order can be immediately reduced to the number field case.
 For an order $S$ which is not maximal, the primes containing an ideal come from the $\mathbb{F}_p$-algebras $S/pS$, and the exponents of the factorization from indices.
<pre><b> Factorization</b>(I::AlgEtQIdl) -> Tup</pre>
 Given an integral fractional $S$-ideal $I \neq S$ coprime with the conductor of $S$ (hence invertible in $S$), returns its factorization into a product of primes of $S$. If $S$ is not known to be maximal, the maximal order is not computed: the primes come from the $\mathbb{F}_p$-algebras $S/pS$ and the exponents from indices.
## Valuations, inertia degree, ramification index and uniformizers
<pre><b> Valuation</b>(x::AlgEtQElt,P::AlgEtQIdl) -> RngIntElt</pre>
 Given an element $x$ and an invertible prime $P$ of an order $S$ (for example, any prime of the maximal order), returns the valuation of $x$ at $P$. The localization of $S$ at $P$ is a discrete valuation ring whose field of fractions is one of the number fields of the algebra, and the valuation of $x$ is the one of its component in that number field: it is Infinity if this component is $0$, for example if $x$ is $0$. The maximal order is not computed.
<pre><b> Valuation</b>(I::AlgEtQIdl,P::AlgEtQIdl) -> RngIntElt</pre>
 Given a fractional ideal $I$ and an invertible prime $P$ of the same order $S$ (for example, any prime of the maximal order), returns the valuation of $I$ at $P$, which is well defined since the localization of $S$ at $P$ is a discrete valuation ring. The maximal order is not computed.
<pre><b> InertiaDegree</b>(P::AlgEtQIdl) -> RngIntElt</pre>
 Given a prime $P$ of an order $S$ above the rational prime $p$, returns the inertia degree of $P$, that is, the degree of the finite field extension $\mathbb{F}_p \to S/P$. If $P$ is invertible, then it is the inertia degree of the unique prime of the maximal order above $P$. The maximal order is not computed.
<pre><b> RamificationIndex</b>(P::AlgEtQIdl) -> RngIntElt</pre>
 Given an invertible prime $P$ of an order $S$ (for example, any prime of the maximal order) above the rational prime $p$, returns the ramification index of $P$, that is, the valuation of $p$ at $P$. The localization of $S$ at $P$ is the localization of the maximal order at the unique prime above $P$, so this is also the ramification index of that prime. The maximal order is not computed.
<pre><b> Uniformizers</b>(PPs::SeqEnum[AlgEtQIdl]) -> SeqEnum</pre>
 Given a sequence of primes $P$ of the maximal order, it returns a sequence of elements $t_P$ such that $t_P$ is a uniformizer at $P$ and a unit at every other prime in the sequence. The output does not depend on the random state.
## Completions
 A prime $P$ of the maximal order of an étale algebra $A$ is generated by a prime $\mathfrak{p}$ of the ring of integers of one component $K$ of $A$ and by $1$ in the other components: the completion $A_P$ of $A$ at $P$ is the $p$-adic field $K_{\mathfrak{p}}$.
<pre><b> Completion</b>(P::AlgEtQIdl : MinPrecision:=20) -> FldPad,Map</pre>
 Given a prime $P$ of the maximal order of an étale algebra $A$, returns the $p$-adic field corresponding to the completion $A_P$ and the natural homomorphism $A\to A_P$ (with preimages). The parameter `MinPrecision` is passed to `Completion`.
## Example 4
 ```
 _<x>:=PolynomialRing(Integers());
 f:=(x^8+16)*(x^8+81);
 A:=EtaleAlgebra(f);
 O:=MaximalOrder(A);
 // Consider a bunch of primes of O and their uniformizers in O.
 pp:=PrimesAbove(2*3*5*7*O);
 unifs:=Uniformizers(pp);
 // We now verify that each element is a uniformizer at the correct prime and a unit everywhere else
 for iP->P in pp do
     AP,mP:=Completion(P);
     iP,[ Valuation(mP(t)) : t in unifs ];
 end for;
 ```
# Quotients
 Let $I$ and $J$ be orders or fractional ideals such that $I\subseteq J$.
 Then the quotient $J/I$ is finite.
 We represent this quotient as a finite abelian group, a finite field, or a finite dimensional vector space over a finite field, depending on the properties of $I$ and $J$.
<pre><b> Quotient</b>(I::AlgEtQIdl, zbJ::SeqEnum[AlgEtQElt]) -> GrpAb, Map</pre>
 Given a fractional ideal $I$ and the $\mathbb{Z}$-basis of an ideal or order $J$ such that $J \subseteq I$, returns the abelian group $Q=I/J$ together with the quotient map $q:A\to Q$ (with preimages), where $A$ is the algebra of $I$.
<pre><b> Quotient</b>(I::AlgEtQIdl, J::AlgEtQIdl) -> GrpAb, Map</pre>
 Given fractional ideals $I$ and $J$ such that $J \subseteq I$, returns the abelian group $Q=I/J$ together with the quotient map $q:A \to Q$ (with preimages), where $A$ is the algebra of $I$.
<pre><b> Quotient</b>(S::AlgEtQOrd, zbJ::SeqEnum[AlgEtQElt]) -> GrpAb, Map</pre>
 Given an order $S$ and the $\mathbb{Z}$-basis of an ideal or order $J$ such that $J \subseteq S$, returns the abelian group $Q=S/J$ together with the quotient map $q:A\to Q$ (with preimages), where $A$ is the algebra of $S$.
<pre><b> ResidueRing</b>(S::AlgEtQOrd,I::AlgEtQIdl) -> GrpAb , Map</pre>
 Given an order $S$ and integral fractional $S$-ideal $I$, returns the abelian group $S/I$ and the quotient map $q:S \to S/I$ (with preimages). Important: the domain of $q$ is the parent algebra of $S$, since the elements of $S$ are expressed as elements of $A$. We stress that the output is a group and does not have a multiplication. This can be obtained by first taking preimages, doing the multiplication, and then applying the projection.
<pre><b> ResidueField</b>(P::AlgEtQIdl) -> FldFin, Map</pre>
 Given a prime $P$ of $S$, returns a finite field $F$ isomorphic to $S/P$ and a surjection (with inverse) $A \to F$, where $A$ is the algebra of $S$ (the elements of $S$ are expressed as elements of $A$).
<pre><b> PrimitiveElementResidueField</b>(P::AlgEtQIdl)->AlgEtQElt</pre>
 Returns an element of the order $S$ of the given prime $P$ that maps to the primitive element of the residue field $S/P$, that is, a generator of the multiplicative group $(S/P)^*$.
<pre><b> QuotientVS</b>(I::AlgEtQOrd, J::AlgEtQOrd, P::AlgEtQIdl) -> ModRng, Map</pre><pre><b> QuotientVS</b>(I::AlgEtQOrd, J::AlgEtQIdl, P::AlgEtQIdl) -> ModRng, Map</pre><pre><b> QuotientVS</b>(I::AlgEtQIdl, J::AlgEtQOrd, P::AlgEtQIdl) -> ModRng, Map</pre><pre><b> QuotientVS</b>(I::AlgEtQIdl, J::AlgEtQIdl, P::AlgEtQIdl) -> ModRng, Map</pre>
 Let $I$, $J$ be orders or fractional ideals, $P$ a fractional $R$-ideal such that:
 - $P$ is prime of some order $R$, with residue field $K$;
 - $J \subseteq I$ and $I/J$ is a vector space $V$ over $K$, say of dimension $d$.
 The intrinsic returns the $K$-vector space $K^d=V$ and the natural surjection $I \to V$ (with preimages).
# Overorders
 Let $R$ be an order in an étale algebra $A$ over $\mathbb{Q}$ with maximal order $\mathcal{O}_A$.
 Since the quotient $\mathcal{O}_A/R$ is finite, it follows that there are only finitely many overorders of $R$.
 The intrinsic `OverOrders` implements the algorithm of T. Hofmann, C. Sircana, "On the computation of overorders", Int. J. Number Theory 16 (2020). The results cited below are from this paper.
 Recall that if $\mathfrak{p}$ is a prime of $R$, then an overorder $S$ of $R$ is a $\mathfrak{p}$-overorder of $R$ if the colon ideal $(R:S)$ is a $\mathfrak{p}$-primary ideal, or, equivalently, the finite $R$-module $S/R$ is only supported at $\mathfrak{p}$ (Definition 5.11 and Lemma 5.12).
 The algorithm can be summarized in two steps.
 The first one builds on the observation that the lattice of inclusions of the overorders of $R$ is the product of the lattice of inclusions of the $\mathfrak{p}$-overorders of $R$, where $\mathfrak{p}$ runs over the singular primes of $R$ (Theorem 5.13).
 The second step consists of computing the $\mathfrak{p}$-overorders of $R$ by recursively constructing minimal overorders whose conductor is a prime above $\mathfrak{p}$ (Propositions 5.2, 5.3 and 5.14, and Algorithm 5.7).
 The first step is done by `OverOrders` (and by `GraphOverOrders` for the graph of inclusions), the second one by `OverOrdersAtPrime`, which uses `MinimalOverOrdersAtPrime`.
<pre><b> IsMaximalAtPrime</b>(R::AlgEtQOrd, P::AlgEtQIdl) -> BoolElt</pre>
 Returns whether the order $R$ is maximal at the prime $P$, that is, if $(R:O)$ is not contained in $P$, where $O$ is the maximal order; equivalently, if $(P:P)=R$.
<pre><b> MinimalOverOrdersAtPrime</b>(R::AlgEtQOrd, P::AlgEtQIdl : CheckIsKnownOrder:=true) -> SetIndx[AlgEtQOrd]</pre>
 Given an order $R$ and a prime $P$ of $R$, returns the minimal overorders $S$ of $R$ whose conductor $(R:S)$ is a $P$-primary ideal of $R$. The minimality assumption forces the conductor $(R:S)$ to be exactly $P$. The parameter `CheckIsKnownOrder` (default `true`) determines whether the output is checked against the global database of known orders. If it is set to `false`, the output is not stored in the attribute `MinimalOverOrders` of $R$.
<pre><b> MinimalOverOrders</b>(R::AlgEtQOrd) -> SetIndx[AlgEtQOrd]</pre>
 Computes the minimal overorders of the order $R$.
<pre><b> OverOrdersAtPrime</b>(R::AlgEtQOrd, P::AlgEtQIdl) -> SeqEnum[AlgEtQOrd]</pre>
 Given an order $R$ and a prime $P$ of $R$, returns $R$ and the overorders $S$ of $R$ whose conductor $(R:S)$ is $P$-primary. They are computed recursively: starting from $R$, for each order $T$ found, the minimal overorders of $T$ whose conductor is a prime of $T$ lying over $P$ are added. The output is sorted by decreasing `Index(S)`, which is the same as increasing index $[S:R]$, with ties broken using `myHash(S)`.
<pre><b> OverOrders</b>(R::AlgEtQOrd : populateoo_in_oo:=false) -> SeqEnum[AlgEtQOrd]</pre><pre><b> FindOverOrders</b>(R::AlgEtQOrd : populateoo_in_oo:=false) -> SeqEnum[AlgEtQOrd]</pre>
 Returns the overorders $S$ of $R$, sorted by decreasing `Index(S)`, which is the same as increasing index $[S:R]$, with ties broken using `myHash(S)`. The overorders are the sums of the $P$-overorders of $R$ (see `OverOrdersAtPrime`), one for each singular prime $P$ of $R$. The parameter `populateoo_in_oo` (default false) determines whether the attribute `OverOrders` of every overorder $T$ of $R$ is filled as well. The maximal order of the algebra is not computed: it is the last overorder, and it is stored as the maximal order of the algebra.
## Lattice of inclusions of the overorders
<pre><b> GraphOverOrders</b>(R::AlgEtQOrd) -> GrphDir</pre>
 Given an order $R$, returns the graph $G$ of minimal inclusions of the overorders of $R$. The vertices of $G$ are integers between $1$ and the number of overorders of $R$, and there is an edge $[i,j]$ if and only if the $j$-th overorder of $R$ is a minimal overorder of the $i$-th. The graph is built from the graphs of the overorders $S$ of $R$ such that $S/R$ is supported only at $P$, for the singular primes $P$ of $R$.
## Example 5
 ```
 _<x>:=PolynomialRing(Integers());
 f:=(x^4+16)*(x^4+81);
 A:=EtaleAlgebra(f);
 E:=EquationOrder(A);
 oo:=OverOrders(E);
 #oo;
 pp:=SingularPrimes(E);
 // We see that the size of the lattice of inclusions of the overorders is the product of the sizes of local component of the lattice.
 #oo eq &*[ #OverOrdersAtPrime(E,P) : P in pp ];
 // Now we consider only the P-overorders S for the first singular prime P.
 // We verify that there is always a positive integer i such that (R:S)^i is invertible in its multiplicator ring.
 ooP:=OverOrdersAtPrime(E,pp[1]);
 #ooP;
 for S in ooP do
     C:=ColonIdeal(E,RestrictToSuborder(OneIdeal(S),E));
     [ IsInvertible(ExtendToMultiplicatorRing(C^i)) : i in [1..10]];
 end for;
 ```
# Trace dual ideals
 Let $I$ be an order or a fractional ideal in an étale algebra $A$ over $\mathbb{Q}$.
 We define the `trace dual ideal` of $I$ as $I^t=\{ a\in A : \mathrm{Tr}_{A/\mathbb{Q}}(a\cdot I) \subseteq \mathbb{Z} \}$.
 For fractional ideals $I$ and $J$ and a unit $a\in A$, we have:
 - if $I \subseteq J$ then $J^t \subseteq I^t$ and $\#(J/I) = \#(I^t/J^t)$;
 - $(aI)^t = \frac{1}{a}I^t$;
 - $(I+J)^t = I^t \cap J^t$;
 - $(I\cap J)^t = I^t + J^t$;
 - $(I:J)^t = I^t\cdot J$.
<pre><b> TraceDualIdeal</b>(I::AlgEtQIdl) -> AlgEtQIdl</pre>
Returns the trace dual ideal of the given fractional ideal.
<pre><b> TraceDualIdeal</b>(O::AlgEtQOrd) -> AlgEtQIdl</pre>
Returns the trace dual ideal of the given order.
# Intermediate fractional ideals
 Let $I$ and $J$ be orders or fractional ideals in an étale algebra over $\mathbb{Q}$ satisfying $J \subseteq I$.
 Since the quotient $I/J$ is finite, there are finitely many fractional ideals $K$ (over a fixed order) such that $J \subseteq K \subseteq I$.
 The following intrinsics allow to compute them.
<pre><b> IntermediateIdeals</b>(I::AlgEtQIdl, J::AlgEtQIdl : Maximal := false, Minimal := false, PrescribedMultiplicatorRing := false) -> SetIndx[AlgEtQIdl]</pre>
 Given fractional $S$-ideals $I$ and $J$ such that $J \subseteq I$, returns all the fractional $S$-ideals $K$ such that $J \subseteq K \subseteq I$. At most one of the boolean parameters `Maximal`, `Minimal` and `PrescribedMultiplicatorRing` can be `true`. If `Maximal` is `true`, then the output contains only the maximal intermediate ideals (in particular, not $I$). If `Minimal` is `true`, then the output contains only the minimal intermediate ideals (in particular, not $J$). If `PrescribedMultiplicatorRing` is `true`, then the output contains only the $K$ such that $(K:K)=S$. Otherwise the output contains $I$ and $J$. The output is produced by recursively computing maximal or minimal intermediate ideals.
<pre><b> IntermediateIdeals</b>(I::AlgEtQIdl, J::AlgEtQIdl, O::AlgEtQOrd : PrescribedMultiplicatorRing := false) -> SetIndx[AlgEtQIdl]</pre>
 Given fractional $S$-ideals $I$ and $J$ and an order $O$ such that
 - $S \subseteq O$,
 - $J \subseteq I$, and
 - $O \subseteq (I:I)$,
 returns all the fractional $S$-ideals $K$ such that
 - $J \subseteq K \subseteq I$, and
 - $O\cdot K = I$.
 If `PrescribedMultiplicatorRing` is `true`, then the output contains only the $K$ such that $(K:K)=S$.
 Note that the output may contain $I$.
 The output is produced by recursively computing maximal intermediate ideals.
<pre><b> IntermediateIdeals</b>(I::AlgEtQIdl, J::AlgEtQIdl, N::RngIntElt) -> SetIndx[AlgEtQIdl]</pre>
 Given fractional $S$-ideals $I$ and $J$ satisfying $J \subseteq I$, and a positive integer $N$, returns all the fractional $S$-ideals $K$ such that:
 - $J \subseteq K \subseteq I$, and
 - $[I:K]=N$.
 The output is produced by recursively computing the maximal ones.
# Ideals with prescribed index
 Let $I$ be a fractional ideal or an order in an étale algebra over $\mathbb{Q}$.
 If $N$ is a positive integer, then there are finitely many fractional ideals $J$ (over the same order) such that $J \subseteq I$ and $[I:J]=N$.
 The following intrinsics allow to compute them. The first ones are for Magma's orders and fractional ideals in number fields (types `RngOrd`, `RngOrdIdl` and `RngOrdFracIdl`), the others for orders and fractional ideals in étale algebras over $\mathbb{Q}$.
 At the prime divisors of $N$ coprime to the conductor of the order (for example, at all of them if the order is the maximal order), one can use the unique factorization into primes to speed up the computation.
<pre><b> IdealsOfIndex</b>(O::RngOrd, N::RngIntElt) -> SeqEnum[RngOrdIdl]</pre>
 Given an order $O$ in a number field and a positive integer $N$, returns all the integral fractional $O$-ideals $I$ of index $[O:I]=N$.
<pre><b> IdealsOfIndex</b>(I::RngOrdIdl, N::RngIntElt) -> SeqEnum[RngOrdIdl]</pre><pre><b> IdealsOfIndex</b>(I::RngOrdFracIdl, N::RngIntElt) -> SeqEnum[RngOrdFracIdl]</pre>
 Given a fractional $O$-ideal $I$ in a number field and a positive integer $N$, with $N$ coprime with the conductor, returns all the fractional $O$-ideals $J$ contained in $I$ with index $[I:J]=N$.
<pre><b> IdealsOfIndex</b>(I::AlgEtQIdl, N::RngIntElt : Method := "Default") -> SeqEnum[AlgEtQIdl]</pre>
 Given a fractional $O$-ideal $I$ and a positive integer $N$, returns all the fractional $O$-ideals $J$ satisfying $J \subseteq I$ and $[I:J]=N$. Write $N=N_1N_2$, where $N_2$ is the product of the prime powers $p^e$ exactly dividing $N$ such that the primes of $O$ above $p$ are invertible, that is, the largest divisor of $N$ coprime to the conductor of $O$. The ideals of index $N_2$ in $I$ are the products of $I$ and of the powers of these primes, which is very fast. For each prime power $p^e$ exactly dividing $N_1$, the ideals of index $p^e$ in $I$ are computed with a slower algorithm, which enumerates the intermediate ideals between $p^eI$ and $I$. The ideals $J$ are the intersections of one ideal of index $N_2$ and one ideal of index $p^e$ for each $p^e$ exactly dividing $N_1$. So the intrinsic is very fast if $N$ is coprime to the conductor of $O$, and otherwise the slower algorithm is used only for the prime powers exactly dividing $N_1$, one at a time. The maximal order is not computed. One can force the slower algorithm for the whole $N$, on the intermediate ideals between $NI$ and $I$, by setting the parameter `Method:="Slow"`.
<pre><b> IdealsOfIndex</b>(O::AlgEtQOrd, N::RngIntElt : Method := "Default") -> SeqEnum[AlgEtQIdl]</pre>
 Given an order $O$ and a positive integer $N$, returns all the $O$-ideals $J$ with index $[O:J]=N$. Write $N=N_1N_2$, where $N_2$ is the product of the prime powers $p^e$ exactly dividing $N$ such that the primes of $O$ above $p$ are invertible, that is, the largest divisor of $N$ coprime to the conductor of $O$. The ideals of index $N_2$ are the products of powers of these primes, which is very fast. For each prime power $p^e$ exactly dividing $N_1$, the ideals of index $p^e$ are computed with a slower algorithm, which enumerates the intermediate ideals between $p^eO$ and $O$. The ideals $J$ are the intersections of one ideal of index $N_2$ and one ideal of index $p^e$ for each $p^e$ exactly dividing $N_1$. So the intrinsic is very fast if $N$ is coprime to the conductor of $O$, and otherwise the slower algorithm is used only for the prime powers exactly dividing $N_1$, one at a time. The maximal order is not computed. One can force the slower algorithm for the whole $N$, on the intermediate ideals between $NO$ and $O$, by setting the parameter `Method:="Slow"`.
# Picard group and unit group
 Let $R$ be an order in an étale algebra $A$ over $\mathbb{Q}$ with maximal order $\mathcal{O}_A$.
 We say that two fractional $R$-ideals $I$ and $J$ are `isomorphic` if there exists a unit $a\in A$ such that $I=aJ$. Observe that this happens if and only if $I$ and $J$ are isomorphic as $R$-modules.
 We refer to the isomorphism class $[I]$ of $I$ as its `ideal class`.
<br> The set of ideal classes of invertible fractional $R$-ideals forms a group under the operation induced by ideal multiplication. This group is called the `Picard group` of $R$ and denoted $\mathrm{Pic}(R)$.
<br> If $K_1\times \ldots \times K_n$ are the components of $A$ then $\mathrm{Pic}(\mathcal{O}_A) = \prod_{i=1}^n\mathrm{Cl}(\mathcal{O}_{K_i})$, where $\mathrm{Cl}(\mathcal{O}_{K_i})$ is the class group of the number field $K_i$.
 Also, the unit group $\mathcal{O}_A^\times$ of $\mathcal{O}_A$ satisfies $\mathcal{O}_A^\times = \mathcal{O}_{K_1}^\times \times \ldots \times \mathcal{O}_{K_n}^\times$.
<br> The Picard group and the unit group of the order $R$ can be computed using the well-known exact sequence (see Remark 3.8 of S. Marseglia, "Computing the ideal class monoid of an order", J. Lond. Math. Soc. (2) 101 (2020), and, for orders in number fields, Theorem 5.6 and Proposition 6.2 of J. Klüners, S. Pauli, "Computing residue class rings and Picard groups of orders", J. Algebra 292 (2005)):
 ```math
 1 \to R^\times \to \mathcal{O}_A^\times \to \dfrac{\left( \mathcal{O}_A/\mathfrak{f} \right)^\times}{\left( R/\mathfrak{f} \right)^\times} \to \mathrm{Pic}(R)\to \mathrm{Pic}(\mathcal{O}_A) \to 1,
 ```
 where $\mathfrak{f}$ is the conductor of $R$, the first, second and third map are the natural maps, the fourth is induced by $a \mapsto (a\mathcal{O}_A \cap R)$ and the last one is induced by the extension map $I \mapsto I\mathcal{O}_A$.
<br> The middle term of the sequence, $R^\times$ and $\mathrm{Pic}(R)$ are computed as in Sections 7 and 8 of the paper of Klüners and Pauli, whose methods extend word by word to étale algebras (see Remark 3.8 of the paper of Marseglia): $(R/\mathfrak{f})^\times$ is computed as a subgroup of $(\mathcal{O}_A/\mathfrak{f})^\times$, $R^\times$ as the kernel of the third map, and $\mathrm{Pic}(R)$ from the sequence, with the fourth map. The group $(\mathcal{O}_A/\mathfrak{f})^\times$ is the product of the groups of the components of $\mathcal{O}_A$, computed by `RayResidueRing` (see F. Hess, S. Pauli, M. E. Pohst, "Computing the multiplicative group of residue class rings", Math. Comp. 72 (2003)).
<br> The intrinsic `IsIsomorphic` uses that two fractional ideals $I$ and $J$ are isomorphic if and only if they are weakly equivalent (see the chapter on weak equivalence classes) and $(I:J)$ is a principal ideal of their multiplicator ring (Corollary 4.5 of the paper of Marseglia).
<br> The following intrinsics allow one to compute all the elements of the sequence.
 If one wants to perform the computation under the GRH bound one has to use the parameter `GRH`: the class groups of the number fields are otherwise computed unconditionally (`Proof:="Full"`), also after `SetClassGroupBounds("GRH")`.
<pre><b> ResidueRingUnits</b>(S::AlgEtQOrd,I::AlgEtQIdl) -> GrpAb,Map</pre><pre><b> ResidueRingUnits</b>(I::AlgEtQIdl) -> GrpAb,Map</pre>
 Given an order $S$ and an integral $S$-ideal $I$ which is the intersection of $S$ with an ideal of the maximal order $\mathcal{O}$, that is, $I = S \cap I\mathcal{O}$ (for example, an ideal of $\mathcal{O}$ contained in $S$, such as the conductor of $S$, or a prime of $S$), returns the group $(S/I)^\times$ and a map to the algebra, which sends each element of $(S/I)^\times$ to a representative in $S$. If $S$ is maximal, the group is computed component by component by `RayResidueRing`. If $S$ is not maximal, then $(S/I)^\times$ is returned as a subgroup of $(\mathcal{O}/I\mathcal{O})^\times$, and the map is defined on $(\mathcal{O}/I\mathcal{O})^\times$.
<pre><b> ResidueRingUnitsSubgroupGenerators</b>(F::AlgEtQIdl) -> SetEnum[AlgEtQElt]</pre>
 Given an integral $S$-ideal $F$ which is the intersection of $S$ with an ideal of the maximal order $\mathcal{O}$ of the algebra, that is, $F = S \cap F\mathcal{O}$ (for example, an ideal of $\mathcal{O}$ contained in $S$, such as the conductor of $S$, or a prime of $S$), returns a set of elements of $S$ whose classes generate $(S/F)^\times$. They are computed prime by prime.
<pre><b> IsPrincipal</b>(I1::AlgEtQIdl : GRH:=false )->BoolElt, AlgEtQElt</pre>
Returns whether the given fractional ideal is a principal ideal (over its order of definition), and, if so, also a generator. The parameter GRH (default false) can be set to true to assume GRH.
<pre><b> PicardGroup</b>( S::AlgEtQOrd : GRH:=false ) -> GrpAb, Map</pre>
 Returns the Picard group $\mathrm{Pic}(S)$ of the order $S$, which is not required to be maximal, and a map from the group to a set of representatives of the ideal classes. The parameter `GRH` (default false) can be set to true to assume GRH. The output is stored in $S$: a result computed without GRH is returned also when GRH is assumed, while a result computed under GRH is computed again when it is asked without GRH. If $S$ is not maximal, the Picard group is computed from the Picard group and the unit group of the maximal order, and from the unit groups of the residue rings modulo the conductor.
<pre><b> ExtensionHomPicardGroups</b>(S::AlgEtQOrd,T::AlgEtQOrd : GRH:=false)->Map</pre>
 Given orders $S$ and $T$ such that $S \subseteq T$, returns the surjective extension map $\mathrm{Pic}(S) \to \mathrm{Pic}(T)$. The parameter `GRH`, default false, is passed to `PicardGroup`.
<pre><b> UnitGroup</b>(S::AlgEtQOrd : GRH:=false ) -> GrpAb, Map</pre>
 Returns the unit group of the order $S$ and a map from it to the algebra. The parameter `GRH` (default false) can be set to true to assume GRH. The output is stored in $S$: a result computed without GRH is returned also when GRH is assumed, while a result computed under GRH is computed again when it is asked without GRH. If $S$ is not maximal, the unit group is computed, as a subgroup of the unit group of the maximal order, from the unit groups of the residue rings modulo the conductor. Then the map computes a unit only when it is evaluated, as a product of powers of the generators of the unit group of the maximal order; it raises an error if one of the exponents has absolute value at least $2^{30}$: such a unit is too large to be written down.
<pre><b> IsIsomorphic</b>(I::AlgEtQIdl, J::AlgEtQIdl : GRH:=false ) -> BoolElt, AlgEtQElt</pre>
 Given two fractional ideals $I$ and $J$ over the same order, checks whether $I=x\cdot J$, for some unit $x$. If so, $x$ is also returned. The parameter `GRH` (default false) can be set to true to assume GRH. The ideals $I$ and $J$ are isomorphic if and only if they are weakly equivalent and $(I:J)$ is a principal ideal of their multiplicator ring.
# Gorenstein, Bass and Cohen-Macaulay
 Let $R$ be an order in an étale algebra $A$ over $\mathbb{Q}$.
 The `(Cohen-Macaulay) type` of $R$ `at a prime` $\mathfrak{p}$ is defined as the minimal number of generators at $\mathfrak{p}$ of the trace dual ideal $R^t$, that is, the dimension $\dim_{R/\mathfrak{p}}(R^t/\mathfrak{p}R^t)$.
 The `(Cohen-Macaulay) type` of $R$ is the maximum of all the local types.
<br> If the type of $R$ at $\mathfrak{p}$ is one, we say that $R$ is `Gorenstein at the prime` $\mathfrak{p}$.
 It follows that if $\mathfrak{p}$ is invertible then $R$ is Gorenstein at $\mathfrak{p}$.
 Moreover, $R$ is Gorenstein at $\mathfrak{p}$ if and only if every ideal with multiplicator ring $R$ is locally principal at $\mathfrak{p}$.
 The order $R$ is said to be `Gorenstein` if it is so at all its (singular) primes.
 This is equivalent to every fractional $R$-ideal $I$ with $(I:I)=R$ being invertible.
<br> The order $R$ is `Bass at the prime` $\mathfrak{p}$ if every overorder $S$ of $R$ is Gorenstein at the finitely many primes above $\mathfrak{p}$. The order $R$ is `Bass` if it is so at all (singular) primes.
 One can show that $R$ is Bass at $\mathfrak{p}$ if and only if $\dim_{R/\mathfrak{p}}(\mathcal{O}_A/\mathfrak{p}\mathcal{O}_A)\leq 2$, where $\mathcal{O}_A$ is the maximal order of $A$.
<br> For the type and the Gorenstein orders, see Definition 3.2 and Propositions 3.1, 3.3 and 3.4 of S. Marseglia, "Cohen-Macaulay type of orders, generators and ideal classes", J. Algebra 658 (2024). For the Bass orders, see Corollary 4.4 and Proposition 4.6 of the same paper, and Definition 5.23 of T. Hofmann, C. Sircana, "On the computation of overorders", Int. J. Number Theory 16 (2020), where the orders which are Bass at $\mathfrak{p}$ are defined by the dimension of $\mathcal{O}_A/\mathfrak{p}\mathcal{O}_A$.
<pre><b> CohenMacaulayTypeAtPrime</b>(S::AlgEtQOrd,P::AlgEtQIdl)->RngIntElt</pre>
 Given an order $S$ and a prime $P$, returns the Cohen-Macaulay type of $S$ at $P$. This integer equals the dimension of $S^t/PS^t$ over $S/P$, where $S^t$ is the trace dual of $S$.
<pre><b> CohenMacaulayType</b>(S::AlgEtQOrd)->RngIntElt</pre>
 Given an order $S$, returns its Cohen-Macaulay type. This integer equals the maximum dimension of $S^t/PS^t$ over $S/P$, where $S^t$ is the trace dual of $S$ and $P$ runs over all (non-Gorenstein) primes of $S$.
<pre><b> IsGorensteinAtPrime</b>(S::AlgEtQOrd,P::AlgEtQIdl) -> BoolElt</pre>
 Given an order $S$ and a prime $P$, returns whether $S$ is Gorenstein at $P$, that is, if every fractional ideal $I$ with $(I:I)=S$ is locally principal at $P$. This happens if and only if the Cohen-Macaulay type of $S$ at $P$ is 1, which is the dimension of $S^t/PS^t$ over $S/P$, where $S^t$ is the trace dual of $S$.
<pre><b> IsGorenstein</b>(O::AlgEtQOrd)->BoolElt</pre>
 Checks if the order $O$ is Gorenstein, that is if the TraceDualIdeal of $O$ is invertible, or equivalently, if all fractional ideals $I$ with $(I:I)=O$ are invertible.
<pre><b> IsBassAtPrime</b>(S::AlgEtQOrd,P::AlgEtQIdl) -> BoolElt</pre>
 Check if the order $S$ is Bass at the prime ideal $P$, that is, if every overorder of $S$ is Gorenstein at the primes lying over $P$. The test is whether $\mathcal{O}/P\mathcal{O}$ has dimension at most 2 over $S/P$, where $\mathcal{O}$ is the maximal order.
<pre><b> IsBass</b>(S::AlgEtQOrd) -> BoolElt</pre>
 Check if the order $S$ is Bass, that is, if every overorder of $S$ is Gorenstein. This happens if and only if $\mathcal{O}/P\mathcal{O}$ has dimension at most 2 over $S/P$ for every prime $P$ of $S$, where $\mathcal{O}$ is the maximal order.
<pre><b> NonGorensteinPrimes</b>(S::AlgEtQOrd)->SeqEnum,SeqEnum</pre>
 Given an order $S$, returns two sequences: the first contains the primes at which $S$ is locally not Gorenstein; the second contains the Cohen-Macaulay types of $S$ at these primes, that is, the dimension of $S^t/PS^t$ over $S/P$, where $S^t$ is the TraceDualIdeal of $S$.
## Example 6
 ```
 // Given an étale algebra A of dimension n over Q, the maximum Cohen-Macaulay type that an order can have is n-1 (see Proposition 4.9 of S. Marseglia, "Cohen-Macaulay type of orders, generators and ideal classes", J. Algebra 658 (2024)).
 // An order with such maximal Cohen-Macaulay type can be found among the overorders of the order Z+p*O_A where p is an arbitrary rational prime. We verify this statement in an example.
 _<x>:=PolynomialRing(Integers());
 f:=x^4+8;
 A:=EtaleAlgebra(f);
 O:=MaximalOrder(A);
 p:=7;
 E:=Order([p*z:z in ZBasis(O)]);
 n:=Dimension(A);
 oo:=OverOrders(E);
 exists{S:S in oo|CohenMacaulayType(S) eq n-1};
 ```
# Weak equivalence classes
 Let $R$ be an order, and $I$ and $J$ be fractional $R$-ideals in an étale algebra $A$ over $\mathbb{Q}$. Then the following statements are equivalent:
 - $I_{\mathfrak{p}} \simeq J_{\mathfrak{p}}$ as $R_{\mathfrak{p}}$-modules for every maximal ideal $\mathfrak{p}$ of $R$.
 - $I_p \simeq J_p$ as $R_p$-modules for every rational prime $p$.
 - $1 \in (I:J)(J:I)$.
 - $I$ and $J$ have the same multiplicator ring, say $S$, and there exists an invertible fractional $S$-ideal $L$ such that $I = LJ$.
 If the previous conditions hold, one says that $I$ and $J$ are `weakly equivalent`; then $L = (I:J)$.
 This is an equivalence relation.
<br> Note that if $I$ is an order, then $J$ is weakly equivalent to $I$ if and only if $J$ is an invertible $I$-ideal. If both $I$ and $J$ are orders then they are weakly equivalent if and only if they are equal.
<br> In the literature, the same notion sometimes goes under the name `local isomorphism`.
 See Proposition 4.1, Remark 4.3 and Corollary 4.5 of S. Marseglia, "Computing the ideal class monoid of an order", J. Lond. Math. Soc. (2) 101 (2020), and Definition 3.5, Remark 3.7 and Proposition 3.8 of S. Marseglia, "Local isomorphism classes of fractional ideals of orders in étale algebras", J. Algebra 673 (2025).
<pre><b> IsWeakEquivalent</b>(I::AlgEtQIdl,J::AlgEtQIdl)->BoolElt,AlgEtQIdl,AlgEtQIdl</pre>
 Given fractional ideals $I$ and $J$, returns whether they are weakly equivalent, that is, if $1 \in (I:J)\cdot(J:I)$. If $I$ and $J$ are weakly equivalent then also the colon ideals $(I:J)$ and $(J:I)$ are returned as ideals over the multiplicator ring of $I$ and $J$. The fractional ideals are not required to be defined over the same order.
<pre><b> IsWeakEquivalent</b>(O1::AlgEtQOrd,O2::AlgEtQOrd)->BoolElt,AlgEtQIdl,AlgEtQIdl</pre>
 Checks if the two orders are weakly equivalent, that is, equal. If so, the unit ideal of $O_1$ is also returned, twice.
<pre><b> IsWeakEquivalent</b>(O::AlgEtQOrd,J::AlgEtQIdl)->BoolElt,AlgEtQIdl,AlgEtQIdl</pre>
 Checks if the ideal $J$ is weakly equivalent to order $O$, that is, if $J$ is invertible in $O$. If so, the inverse $(O:J)$ and $J$ are also returned.
<pre><b> IsWeakEquivalent</b>(J::AlgEtQIdl,O::AlgEtQOrd)->BoolElt,AlgEtQIdl,AlgEtQIdl</pre>
 Checks if the ideal $J$ is weakly equivalent to order $O$, that is, if $J$ is invertible in $O$. If so, $J$ and its inverse $(O:J)$ are also returned.
<pre><b> IsWeaklyEquivalent</b>(I::AlgEtQIdl,J::AlgEtQIdl)->BoolElt,AlgEtQIdl,AlgEtQIdl</pre>
 Checks if $I$ and $J$ are weakly equivalent, that is, if $1 \in (I:J)\cdot(J:I)$, or equivalently, if $I$ and $J$ are locally equivalent at all primes of their common multiplicator ring. If $I$ and $J$ are weakly equivalent then also the colon ideals $(I:J)$ and $(J:I)$ are returned as ideals over the multiplicator ring of $I$ and $J$. This function does not require that the ideals are defined over the same order.
<pre><b> IsWeaklyEquivalent</b>(O1::AlgEtQOrd,O2::AlgEtQOrd)->BoolElt,AlgEtQIdl,AlgEtQIdl</pre>
 Checks if the two orders are weakly equivalent, that is, equal. If so, the unit ideal of $O_1$ is also returned, twice.
<pre><b> IsWeaklyEquivalent</b>(O::AlgEtQOrd,J::AlgEtQIdl)->BoolElt,AlgEtQIdl,AlgEtQIdl</pre>
 Checks if the ideal $J$ is weakly equivalent to order $O$, that is, if $J$ is invertible in $O$. If so, the inverse $(O:J)$ and $J$ are also returned.
<pre><b> IsWeaklyEquivalent</b>(J::AlgEtQIdl,O::AlgEtQOrd)->BoolElt,AlgEtQIdl,AlgEtQIdl</pre>
 Checks if the ideal $J$ is weakly equivalent to order $O$, that is, if $J$ is invertible in $O$. If so, $J$ and its inverse $(O:J)$ are also returned.
# Weak equivalence class monoid
 Let $R$ be an order in an étale algebra over $\mathbb{Q}$. Then ideal multiplication induces a commutative monoid structure on the set of weak equivalence classes of fractional $R$-ideals called the `weak equivalence class monoid` of $R$. This commutative monoid, which we denote by $\mathcal{W}(R)$, is finite and has unit element given by the class of $R$. See Proposition 4.1 and Definition 4.2 of S. Marseglia, "Computing the ideal class monoid of an order", J. Lond. Math. Soc. (2) 101 (2020).
<br> In MAGMA, there are two ways of computing $\mathcal{W}(R)$. The first returns it as a sequence of representatives of the classes. The second one returns it as an abstract commutative monoid, each element representing a class, together with a map returning a representative of each class. Further details will be given in the next subsections.
## Weak equivalence class monoid as a sequence of representatives
 Since the multiplicator ring is an invariant of the weak equivalence class of a fractional $R$-ideal, we have a partitioning $\mathcal{W}(R) = \bigsqcup_S \mathcal{W}_S(R)$, where the disjoint union is taken over the overorders $S$ of $R$ and $\mathcal{W}_S(R)$ is the subset of $\mathcal{W}(R)$ consisting of the weak equivalence classes of fractional $R$-ideals with multiplicator ring $S$.
 Let $S$ be an overorder of $R$. If $S$ is Gorenstein then $\mathcal{W}_S(R)$ consists only of the class defined by $S$. If $S$ has Cohen-Macaulay type $2$ and $\mathfrak{p}$ is a prime of $S$, then each fractional $R$-ideal $I$ with multiplicator ring $S$ satisfies either $I_\mathfrak{p} \simeq S_\mathfrak{p}$ or $I_\mathfrak{p} \simeq S^t_\mathfrak{p}$. The second possibility occurs precisely when $S$ has Cohen-Macaulay type $2$ at the primes $\mathfrak{p}$. These classification results provide a very efficient method to compute $\mathcal{W}_S(R)$ for orders $S$ with Cohen-Macaulay type $\leq 2$. For the general case, an algorithm that includes a more expensive enumeration step is provided.
<br> For further details, see:
 - Corollary 5.3 (Gorenstein orders), and Theorem 6.2 and Corollary 6.5 (Cohen-Macaulay type $2$) of S. Marseglia, "Cohen-Macaulay type of orders, generators and ideal classes", J. Algebra 658 (2024).
 - The algorithms ComputeWbar and ComputeW (Theorems 8.1 and 8.3) of S. Marseglia, "Local isomorphism classes of fractional ideals of orders in étale algebras", J. Algebra 673 (2025), for the general case.
<pre><b> WeakEquivalenceClassesWithPrescribedMultiplicatorRing</b>(S::AlgEtQOrd) -> SeqEnum[AlgEtQIdl]</pre><pre><b> WKICM_bar</b>(S::AlgEtQOrd) -> SeqEnum[AlgEtQIdl]</pre>
 Given an order $S$, returns representatives $I$ of all weak equivalence classes of fractional $S$-ideals satisfying $(I:I)=S$.
<pre><b> WeakEquivalenceClassMonoid</b>(E::AlgEtQOrd)->SeqEnum[AlgEtQIdl]</pre><pre><b> WKICM</b>(E::AlgEtQOrd)->SeqEnum[AlgEtQIdl]</pre>
 Given an order $E$, returns a set of representatives of the weak equivalence class monoid $\mathcal{W}(E)$.
<pre><b> PopulateWKICM_bar</b>(E::AlgEtQOrd)</pre>
 Given an order $E$, computes and stores the overorders of $E$ (see `OverOrders`) and, for each overorder $S$ of $E$, the weak equivalence classes with multiplicator ring $S$ (see `WKICM_bar`), with the same recursion as `WKICM`, but without building the sequence of all weak equivalence classes of $E$ and of the orders visited by the recursion. It is called by `WKICM`, `ICM` and `WeakEquivalenceClassMonoidAbstract`.
## Abstract representation of the weak equivalence class monoid
 The second method to compute $\mathcal{W}(R)$ returns an abstract representation of the monoid together with a map giving representatives. The monoid is of type `AlgEtQWECM` and each class is of type `AlgEtQWECMElt`. Classes can be created by feeding to the operator `!` an overorder $S$ of $R$, or a fractional $S$-ideal for an overorder $S$ of $R$.
 Whenever a class is created a representative is stored in an attribute.
 This representative can be changed using the intrinsic `SetRepresentative`.
 Classes can be multiplied using the operator `*`. Whenever two classes are multiplied, the result is stored in the attribute `MultiplicationTable` of the monoid.
 The intrinsic `Localization` returns the weak equivalence class monoid of the overorder $R+\mathfrak{p}^k\mathcal{O}$ of $R$, for a prime $\mathfrak{p}$ of $R$ and $k$ big enough, which equals $R$ locally at $\mathfrak{p}$ and is maximal at the other primes. These are the orders used in Section 4 of S. Marseglia, "Local isomorphism classes of fractional ideals of orders in étale algebras", J. Algebra 673 (2025), to split the computation of $\mathcal{W}(R)$ into local pieces.
<pre><b> '!'</b>(W::AlgEtQWECM, x::.) -> AlgEtQWECMElt</pre>
 Given a weak equivalence class monoid $W$, coerces $x$ into $W$, when possible.
<pre><b> 'in'</b>(x::AlgEtQWECMElt,W::AlgEtQWECM) -> BoolElt</pre>
 Returns whether the class $x$ is in the weak equivalence class monoid $W$.
<pre><b> Parent</b>(x::AlgEtQWECMElt)->AlgEtQWECM</pre>
 Returns the parent of $x$, that is, the weak equivalence class monoid it belongs to.
<pre><b> Ideal</b>(x::AlgEtQWECMElt)->AlgEtQIdl</pre>
Returns the stored ideal representing the class.
<pre><b> MultiplicatorRing</b>(x::AlgEtQWECMElt)->AlgEtQOrd</pre>
Returns the multiplicator ring of the class.
<pre><b> 'eq'</b>(x::AlgEtQWECMElt,y::AlgEtQWECMElt)->BoolElt</pre>
Equality testing for classes.
<pre><b> Hash</b>(x::AlgEtQWECMElt) -> RngIntElt</pre>
Returns a hash value of the class, computed from the stored representative, so that equal classes have the same hash value. The value is stored in the attribute HashValue, and it does not change if the representative is changed with SetRepresentative. Magma uses it to build sets, indexed sets and associative arrays of classes, like the multiplication table of the monoid: only classes with the same hash value are compared with eq. Different classes might have the same hash value: this only costs an extra comparison.
<pre><b> SetRepresentative</b>(x::AlgEtQWECMElt,J::AlgEtQIdl)</pre>
 Given a class $x$ and a fractional ideal $J$ weakly equivalent to the stored representative, changes the attribute `Ideal` of the class to $J$.
<pre><b> MultiplicationTable</b>(W::AlgEtQWECM)->Assoc</pre>
 Computes the multiplication table of $W$. It is returned as an associative array where, given two classes $x$ and $y$ of $W$, the value at the key $\{x,y\}$ is $x*y$.
<pre><b> '*'</b>(x::AlgEtQWECMElt,y::AlgEtQWECMElt)->AlgEtQWECMElt</pre>
Returns the weak equivalence class corresponding to the product of the two given classes.
<pre><b> '^'</b>(x::AlgEtQWECMElt,n::RngIntElt)->AlgEtQWECMElt</pre>
 Given a weak equivalence class $x$ and a non-negative integer $n$, returns the weak equivalence class $x^n$.
<pre><b> IsOne</b>(x::AlgEtQWECMElt)->BoolElt</pre>
Returns whether the given class is the neutral element of the weak equivalence class monoid it belongs to.
<pre><b> IsIdempotent</b>(x::AlgEtQWECMElt)->BoolElt</pre>
Returns whether the given class is an idempotent of the weak equivalence class monoid it belongs to.
<pre><b> WeakEquivalenceClassMonoidAbstract</b>(R::AlgEtQOrd) -> AlgEtQWECM,Map</pre>
 Given an order $R$, returns the weak equivalence class monoid $W$ of $R$ together with a map (with preimages) sending each class of $W$ to a representative (determined by WeakEquivalenceClassMonoid).
<pre><b> Order</b>(W::AlgEtQWECM)->AlgEtQOrd</pre>
 Returns the order of $W$.
<pre><b> Array</b>(W::AlgEtQWECM)->Assoc</pre>
 Returns the underlying associative array of $W$, which is indexed by the overorders of the order $R$ of $W$ and has values given by the weak equivalence classes with prescribed multiplicator ring.
<pre><b> RepresentativeMap</b>(W::AlgEtQWECM)->Map</pre>
 Returns the map from $W$ to the set of ideals which returns the representative of each class.
<pre><b> 'eq'</b>(W::AlgEtQWECM,WW::AlgEtQWECM)->BoolElt</pre>
Equality testing for weak equivalence class monoids, that is, if the underlying orders are equal.
<pre><b> '#'</b>(W::AlgEtQWECM)->RngIntElt</pre>
 Returns the size of $W$.
<pre><b> Classes</b>(W::AlgEtQWECM)->SeqEnum[AlgEtQWECMElt]</pre>
 Returns the sequence of classes in $W$.
<pre><b> Representatives</b>(W::AlgEtQWECM)->SeqEnum[AlgEtQIdl]</pre>
 Returns the sequence of representatives of the classes in $W$.
<pre><b> One</b>(W::AlgEtQWECM)->AlgEtQWECMElt</pre>
 Returns the neutral element of $W$.
<pre><b> Random</b>(W::AlgEtQWECM)->AlgEtQWECMElt</pre>
 Returns a random element of $W$.
<pre><b> Idempotents</b>(W::AlgEtQWECM)->SeqEnum[AlgEtQWECMElt]</pre>
 Returns the sequence of idempotent classes of $W$.
<pre><b> Localization</b>(W::AlgEtQWECM,P::AlgEtQIdl)->AlgEtQWECM</pre>
 Given the weak equivalence class monoid of an order $R$ in the étale algebra $K$ and a prime $P$ of $R$, returns the weak equivalence class monoid of the unique overorder of $R$ which is locally equal to $R$ at $P$ and locally maximal at every other prime. This order is $R+P^k O$, where $O$ is the maximal order of $K$ and $k$ is a non-negative big-enough integer.
<pre><b> IsGeneratingSet</b>(W::AlgEtQWECM,seq::SeqEnum[AlgEtQWECMElt])->BoolElt</pre>
 Given a weak equivalence class monoid $W$ and a sequence of classes in $W$, returns whether the sequence is a generating set of $W$.
<pre><b> IsGeneratingSet</b>(W::AlgEtQWECM,seq::SeqEnum[AlgEtQIdl])->BoolElt</pre>
 Given the weak equivalence class monoid $W$ of $R$ and a sequence of fractional $R$-ideals, returns whether the sequence represents a generating set of $W$.
# Ideal class monoid
 Let $R$ be an order in an étale algebra $A$ over $\mathbb{Q}$. Ideal multiplication induces the structure of commutative monoid on the set of ideal classes of $R$, which we then call `ideal class monoid` of $R$.
 We denote it by $\mathcal{I}(R)$.
 The unit element of $\mathcal{I}(R)$ is the class of any principal fractional $R$-ideal.
 See Definition 3.1 of S. Marseglia, "Computing the ideal class monoid of an order", J. Lond. Math. Soc. (2) 101 (2020), where $\mathcal{I}(R)$ is denoted by $\mathrm{ICM}(R)$.
<br> In MAGMA there are two ways of computing the ideal class monoid, which are described in the next subsections.
## Representatives of the ideal class monoid
 The first method to compute the ideal class monoid returns a sequence of representatives of the ideal classes.
 We have a partitioning $\mathcal{I}(R) = \bigsqcup_S \mathcal{I}_S(R)$ where the disjoint union is taken over the overorders $S$ of $R$ and $\mathcal{I}_S(R)$ is the subset of $\mathcal{I}(R)$ consisting of ideal classes with multiplicator ring $S$.
 The computation is then performed by first computing $\mathcal{W}(R)$ and then observing that for each overorder $S$ of $R$, the Picard group $\mathrm{Pic}(S)$ acts freely on $\mathcal{I}_S(R)$ with quotient space $\mathcal{W}_S(R)$: see Theorem 4.6 of S. Marseglia, "Computing the ideal class monoid of an order", J. Lond. Math. Soc. (2) 101 (2020).
<pre><b> IdealClassMonoid</b>(S::AlgEtQOrd : GRH:=false ) -> SeqEnum</pre><pre><b> ICM</b>(S::AlgEtQOrd : GRH:=false ) -> SeqEnum</pre>
 Given an order $S$, returns a sequence of fractional $S$-ideals representing the ideal classes. The parameter `GRH` (default false) can be set to true to assume GRH in the computation of the Picard groups of the overorders of $S$. The output is stored in $S$: a result computed without GRH is returned also when GRH is assumed, while a result computed under GRH is computed again when it is asked without GRH. The ideal classes are computed from the weak equivalence classes and the Picard groups of the overorders of $S$.
<pre><b> IdealClassesWithPrescribedMultiplicatorRing</b>(S::AlgEtQOrd : GRH:=false ) -> SeqEnum</pre><pre><b> ICM_bar</b>(S::AlgEtQOrd : GRH:=false ) -> SeqEnum</pre>
 Given an order $S$, returns a sequence containing all representatives of the ideal classes of fractional $S$-ideals with multiplicator ring $S$. The parameter `GRH` (default false) can be set to true to assume GRH in the computation of the Picard group of $S$. The output is stored in $S$: a result computed without GRH is returned also when GRH is assumed, while a result computed under GRH is computed again when it is asked without GRH. The ideal classes are computed from the weak equivalence classes with multiplicator ring $S$ and the Picard group of $S$.
## Abstract representation of the ideal class monoid
 The second method to compute the ideal class monoid of an order $R$, returns an abstract representation of $\mathcal{I}(R)$ with type `AlgEtQICM` together with a map to a set of representatives. Each class has type `AlgEtQICMElt`, and it is internally represented as a pair consisting of a weak equivalence class (of type `AlgEtQWECMElt`) and an element of the representation of $\mathrm{Pic}(S)$ (as an abstract abelian group), where $S$ is the corresponding multiplicator ring: see Theorem 4.6 of S. Marseglia, "Computing the ideal class monoid of an order", J. Lond. Math. Soc. (2) 101 (2020). This representation is more efficient than the previous one, since it does not need to compute in advance and store a representative for each ideal class.
 Ideal classes can be created using the coercion operator `!` starting from an overorder $S$ of $R$ or a fractional $S$-ideal. Ideal classes can be multiplied using the operator `*`.
<pre><b> '!'</b>(icm::AlgEtQICM, x::.) -> AlgEtQICMElt</pre>
 Coerce $x$ into $\mathrm{icm}$, when possible.
<pre><b> 'in'</b>(x::AlgEtQICMElt,icm::AlgEtQICM) -> BoolElt</pre>
 Returns whether $x$ is in $\mathrm{icm}$.
<pre><b> Parent</b>(x::AlgEtQICMElt)->AlgEtQICM</pre>
 Returns the parent of $x$, that is, the ideal class monoid it belongs to.
<pre><b> WEClass</b>(x::AlgEtQICMElt)->AlgEtQWECMElt</pre>
 Returns the weak equivalence class of $x$.
<pre><b> PicClass</b>(x::AlgEtQICMElt)->GrpAbElt,Map</pre>
 Returns the element of the abstract abelian group representing the Picard group $\mathrm{Pic}(T)$, where $T$ is the multiplicator ring of $x$, together with the map from $\mathrm{Pic}(T)$ to the set of representing ideals.
<pre><b> Ideal</b>(x::AlgEtQICMElt)->AlgEtQIdl</pre>
Returns a deterministically computed ideal representing the given ideal class. This is not stored in an attribute to save memory.
<pre><b> MultiplicatorRing</b>(x::AlgEtQICMElt)->AlgEtQOrd</pre>
Returns the multiplicator ring of the given ideal class.
<pre><b> 'eq'</b>(x::AlgEtQICMElt,y::AlgEtQICMElt)->BoolElt</pre>
Returns whether the two elements define the same class.
<pre><b> Hash</b>(x::AlgEtQICMElt) -> RngIntElt</pre>
Returns a hash value of the ideal class, computed from its weak equivalence class and from the coordinates of its class in the Picard group, so that equal classes have the same hash value. The value is stored in the attribute HashValue. Magma uses it to build sets, indexed sets and associative arrays of ideal classes: only ideal classes with the same hash value are compared with eq. Different ideal classes might have the same hash value: this only costs an extra comparison.
<pre><b> '*'</b>(x::AlgEtQICMElt,y::AlgEtQICMElt)->AlgEtQICMElt</pre>
Returns the ideal class corresponding to the product of the two given ideal classes.
<pre><b> '^'</b>(x::AlgEtQICMElt,n::RngIntElt)->AlgEtQICMElt</pre>
 Given an ideal class $x$ and a non-negative integer $n$, returns the ideal class $x^n$.
<pre><b> IdealClassMonoidAbstract</b>(R::AlgEtQOrd : GRH:=false) -> AlgEtQICM,Map</pre>
 Returns the ideal class monoid of the given order together with a map (with preimages) sending each class to a representative (determined by `WeakEquivalenceClassMonoid` and `PicardGroup`). The parameter `GRH` (default false) can be set to true to assume GRH: it is used for all the Picard groups of the overorders, also by the operations on the classes. The monoid keeps the Picard groups it uses, so that its classes remain valid after the Picard groups of the overorders are computed again without GRH (e.g. by `ICM`). The output is stored in $R$: a monoid computed without GRH is returned also when GRH is assumed, while one computed under GRH is computed again when it is asked without GRH (as for `PicardGroup`), unless none of the Picard groups it has used depends on GRH (e.g. because they had been computed before without GRH): then it is returned, and it does not assume GRH from then on.
<pre><b> IsOne</b>(x::AlgEtQICMElt)->BoolElt</pre>
Returns whether the given ideal class is the neutral element of the ideal class monoid it belongs to.
<pre><b> IsInvertibleInMultiplicatorRing</b>(x::AlgEtQICMElt)->BoolElt</pre>
Returns whether the given ideal class is invertible in its own multiplicator ring.
<pre><b> Order</b>(icm::AlgEtQICM)->AlgEtQOrd</pre>
Returns the order of the given ideal class monoid.
<pre><b> RepresentativeMap</b>(icm::AlgEtQICM)->Map</pre>
Returns the map from the given ideal class monoid to the set of ideals which returns the representative of each class.
<pre><b> 'eq'</b>(icm1::AlgEtQICM,icm2::AlgEtQICM)->BoolElt</pre>
Returns whether the two ideal class monoids are the same, that is, if the underlying orders are so.
<pre><b> '#'</b>(icm::AlgEtQICM)->RngIntElt</pre>
Returns the size of the given ideal class monoid.
<pre><b> Classes</b>(icm::AlgEtQICM)->SeqEnum[AlgEtQICMElt]</pre>
Returns the sequence of the classes in the given ideal class monoid.
<pre><b> Representatives</b>(icm::AlgEtQICM)->SeqEnum[AlgEtQIdl]</pre>
Returns the sequence of representatives of the classes in the given ideal class monoid.
<pre><b> One</b>(icm::AlgEtQICM)->AlgEtQICMElt</pre>
Returns the neutral element of the given ideal class monoid.
<pre><b> Random</b>(icm::AlgEtQICM)->AlgEtQICMElt</pre>
Returns a random element of the given ideal class monoid.
# Totally real, CM and complex conjugation of étale algebras
 Let $A$ be an étale algebra over $\mathbb{Q}$ with components $K_1\times\cdots\times K_n$.
 We say that $A$ is `totally real` if $\varphi(A)\subseteq\mathbb{R}$ for every homomorphism $\varphi:A\to\mathbb{C}$, that is, if every component $K_i$ is a totally real field (see `IsTotallyReal`). A `CM-field` is a totally imaginary quadratic extension of a totally real field.
 We say that $A$ `has complex conjugation` if it has an involution $\overline{\cdot}$ such that $\varphi(\overline{a})=\overline{\varphi(a)}$ for every $a\in A$ and every homomorphism $\varphi:A\to\mathbb{C}$. This happens if and only if every component $K_i$ is a CM-field or a totally real field, on which the involution is the identity (see `HasComplexConjugate`). We say that $A$ is a `CM-étale algebra` if every component $K_i$ is a CM-field (see `IsCMEtaleAlgebra`).
<br> Let $A$ be an étale algebra with complex conjugation. Given an element of $A$, an order or a fractional ideal in $A$, we say that it is `conjugate stable` if it equals its complex conjugate. An ideal is considered as an ideal of its order: if this order is not conjugate stable, then the ideal is not conjugate stable, even if it equals its complex conjugate as a lattice.
 An element $a$ of $A$ is called `totally imaginary` if $a=-\overline{a}$. An element $a$ of $A$ is totally real, that is, $\varphi(a)$ is real for every homomorphism $\varphi:A\to\mathbb{C}$, if and only if $a=\overline{a}$. Totally real and totally positive elements are defined in every étale algebra, also when it has no complex conjugation: see the section on them below.
<pre><b> IsTotallyReal</b>(A::AlgEtQ) -> BoolElt</pre>
 Returns whether the étale algebra $A$ is totally real, that is, whether every component is a totally real field.
<pre><b> HasComplexConjugate</b>(A::AlgEtQ) -> BoolElt</pre>
 Returns whether $A$ has a complex conjugation, that is, whether every component is a CM-field or a totally real field (on which complex conjugation is the identity). The CM-étale algebras are the ones whose components are all CM-fields (see `IsCMEtaleAlgebra`).
<pre><b> IsCMEtaleAlgebra</b>(A::AlgEtQ) -> BoolElt</pre>
 Returns whether $A$ is a CM-étale algebra, that is, whether every component is a CM-field.
<pre><b> ComplexConjugate</b>(x::AlgEtQElt) -> AlgEtQElt</pre>
Returns the complex conjugate of the argument, an element of an étale algebra with complex conjugation (see HasComplexConjugate).
<pre><b> IsConjugateStable</b>(O::AlgEtQOrd) -> BoolElt,AlgEtQOrd</pre>
 Given an order $O$ in an étale algebra with complex conjugation (see `HasComplexConjugate`), returns whether $O$ is conjugate stable and the complex conjugate.
<pre><b> ComplexConjugate</b>(O::AlgEtQOrd) -> AlgEtQOrd</pre>
 Given an order $O$ in an étale algebra with complex conjugation (see `HasComplexConjugate`), returns the complex conjugate of $O$.
<pre><b> IsConjugateStable</b>(I::AlgEtQIdl) -> BoolElt,AlgEtQIdl</pre>
 Given a fractional ideal $I$ in an étale algebra with complex conjugation (see `HasComplexConjugate`), returns whether $I$ is conjugate stable, as an ideal of its order, and the complex conjugate. If the order of $I$ is not conjugate stable, then the answer is false, even if the lattice $I$ equals its complex conjugate, and the second output will be defined over the complex conjugate of the order.
<pre><b> ComplexConjugate</b>(I::AlgEtQIdl) -> AlgEtQIdl</pre>
 Given a fractional ideal $I$ in an étale algebra with complex conjugation (see `HasComplexConjugate`), returns the complex conjugate of $I$. If the order of $I$ is not conjugate stable, then the result will be defined over the complex conjugate of the order.
## Totally real and totally positive elements and units
 Let $A$ be an étale algebra over $\mathbb{Q}$. An element $a$ of $A$ is called `totally real` if $\varphi(a)$ is a real number for every homomorphism $\varphi:A\to\mathbb{C}$, and `totally positive` if moreover $\varphi(a)>0$ for every such $\varphi$. In particular, a totally positive element is not a zero-divisor. Both properties are decided exactly, from the minimal polynomials of the components of $a$, and not from approximations of the complex numbers $\varphi(a)$.
 The totally real elements of $A$ form a subalgebra $F$, called the `totally real subalgebra` of $A$: it is the product of the largest totally real subfields of the components of $A$ (see `TotallyRealSubAlgebra`). If $A$ has complex conjugation (see the section on totally real, CM and complex conjugation of étale algebras, with `IsTotallyReal`, `HasComplexConjugate` and `IsCMEtaleAlgebra`), then $F$ consists of the elements fixed by it. No complex conjugation is needed in this section: for example, in $\mathbb{Q}(\sqrt[3]{2})$ the totally real elements are the rational numbers.
 For an order $S$ in $A$, the totally real units of $S$ and the totally positive ones are returned as subgroups of the group $S^*$ given by `UnitGroup(S)`. They are computed without writing down the units of $S$, so they work also when $S^*$ has a huge index in the unit group of the maximal order.
<pre><b> IsTotallyReal</b>(a::AlgEtQElt) -> BoolElt</pre>
 Returns whether $a$ is totally real, that is, whether $\varphi(a)$ is real for every homomorphism $\varphi$ from the algebra of $a$ to $\mathbb{C}$. The test is exact.
<pre><b> IsTotallyRealPositive</b>(a::AlgEtQElt) -> BoolElt</pre>
 Returns whether $a$ is totally positive, that is, whether $\varphi(a)$ is real and positive for every homomorphism $\varphi$ from the algebra of $a$ to $\mathbb{C}$. The test is exact.
<pre><b> TotallyRealSubAlgebra</b>(K::AlgEtQ) -> AlgEtQ,Map</pre>
 Given an étale algebra $K$, returns its totally real subalgebra $F$, that is, the subalgebra of the totally real elements of $K$, together with an embedding $F\to K$. The algebra $F$ is the product of the largest totally real subfields of the components of $K$: for a CM-field this is the subfield fixed by complex conjugation, while for a component that is neither a CM-field nor totally real it is found among all the subfields of the component, which can be slow if there are many (for example, for a field of degree $32$ with more than a hundred subfields). If $K$ is totally real, then $F$ is $K$ itself and the embedding is the identity.
<pre><b> TotallyRealUnitGroup</b>(S::AlgEtQOrd : GRH:=false) -> Grp</pre>
 Given an order $S$ in an étale algebra, returns the group of totally real units of $S$, as a subgroup of $S^*$. The parameter `GRH` (default false) can be set to true to assume GRH: it is passed to `UnitGroup`. The output is stored in $S$: a result computed without GRH is returned also when GRH is assumed, while a result computed under GRH is computed again when it is asked without GRH.
<pre><b> TotallyRealPositiveUnitGroup</b>(S::AlgEtQOrd : GRH:=false) -> Grp</pre>
 Given an order $S$ in an étale algebra, returns the group of totally positive units of $S$, as a subgroup of $S^*$. The signs of the units at the real places are computed exactly. The parameter `GRH` (default false) can be set to true to assume GRH: it is passed to `UnitGroup`. The output is stored in $S$: a result computed without GRH is returned also when GRH is assumed, while a result computed under GRH is computed again when it is asked without GRH.
# CM-types of a CM-étale algebra
 Let $A$ be a CM-étale algebra of dimension $2g$ over $\mathbb{Q}$. Then complex conjugation acts on $\mathrm{Homs}(A,\mathbb{C})$. We denote this action with $\overline{\cdot}$. A `CM-type` $\Phi$ of $A$ is a set of $g$ elements of $\mathrm{Homs}(A,\mathbb{C})$ such that $\mathrm{Homs}(A,\mathbb{C}) = \Phi \sqcup \overline{\Phi}$.
 Given a CM-type $\Phi$ and a totally imaginary element $b\in A^\times$, we say that $b$ is $\Phi$-`positive` if $\Im(\varphi(b))>0$ for every $\varphi\in \Phi$. Two totally imaginary elements $b$ and $b'$ in $A^\times$ represent the same CM-type $\Phi$ if and only if $b/b'$ is totally real and totally positive.
<br> In MAGMA a CM-type of a CM-algebra $A$ has type `AlgEtQCMType` and it is determined by $g$ homomorphisms to $\mathbb{C}$ or by a $\Phi$-positive element.
<pre><b> CMType</b>(seq::SeqEnum[Map]) -> AlgEtQCMType</pre><pre><b> CreateCMType</b>(seq::SeqEnum[Map]) -> AlgEtQCMType</pre>
 Given a sequence of homomorphisms from a CM-algebra to $\mathbb{C}$, one per conjugate pair, it returns the corresponding CMType.
<pre><b> CMType</b>( b::AlgEtQElt  ) -> AlgEtQCMType</pre><pre><b> CreateCMType</b>( b::AlgEtQElt  ) -> AlgEtQCMType</pre>
 Given a totally imaginary element $b$ in a CM-étale algebra $A$ such that $b\in A^\times$, returns the CM-type $\Phi$ for which $b$ is $\Phi$-positive, that is, $\Im(\varphi(b))>0$ for every $\varphi\in\Phi$.
<pre><b> CMPositiveElement</b>( PHI::AlgEtQCMType )->AlgEtQElt</pre><pre><b> CMPosElt</b>( PHI::AlgEtQCMType )->AlgEtQElt</pre>
 Given a CMType $\Phi$ returns a totally imaginary $\Phi$-positive element (which uniquely determines $\Phi$). The output does not depend on the random state.
<pre><b> Homs</b>( PHI::AlgEtQCMType : Precision := 0 )->SeqEnum[Map]</pre>
 Given a CM-type $\Phi$, returns the sequence of maps to the complex field. The vararg `Precision` determines the precision of the codomains of the maps: by default (`0`) it is the precision of the stored maps, or the default real field precision if none is stored. If no maps are stored, they are stored with this precision. Otherwise, with a different precision, the maps with that precision are returned and the stored ones are not changed (use `ChangePrecision` for that).
<pre><b> 'eq'</b>(PHI1 :: AlgEtQCMType, PHI2::AlgEtQCMType : Precision := _Precision(GetDefaultRealField()))->BoolElt</pre>
 Returns whether two CM-types are equal. This happens if and only if the quotient of (any) two $\Phi$-positive elements (see `CMPositiveElement`) is totally real and totally positive. The test is exact (see `IsTotallyRealPositive`). The vararg `Precision` is not used: it is kept for compatibility with older versions of the package, in which the test was numerical.
<pre><b> Precision</b>(PHI :: AlgEtQCMType)->RngIntElt</pre>
Returns the precision of the given CM-type, that is, the codomain of each homomorphism is ComplexField(Precision).
<pre><b> ChangePrecision</b>(PHI0 :: AlgEtQCMType, prec::RngIntElt )->AlgEtQCMType</pre>
Given a CM-type and a positive integer, returns a new CM-type, equal to the given one, whose homomorphisms have codomain the complex field with the given precision. The given CM-type is not modified: use ChangePrecision(~PHI,prec) for that.
<pre><b> ChangePrecision</b>(~PHI :: AlgEtQCMType, prec::RngIntElt )</pre>
Changes the precision of the given CM-type, that is, the codomain of each homomorphism will be ComplexField(Precision).
<pre><b> AllCMTypes</b>(A::AlgEtQ : Precision := 0 ) -> SeqEnum[AlgEtQCMType]</pre>
Returns all the CM-types of the given CM-étale algebra. The parameter Precision determines the precision of the output: by default (0) it is the precision of the stored CM-types, or the default real field precision if none are stored. With a different precision, copies of the stored CM-types with that precision are returned (see ChangePrecision).
# Printing and Saving
<pre><b> PrintSeqAlgEtQElt</b>(seq::SeqEnum[AlgEtQElt]) -> SeqEnum,MonStgElt</pre>
Given a sequence of elements, returns a sequence of tuples of sequence of rational numbers that can be coerced into the original algebra to obtain the input sequence. As a second output, returns a string that can be printed to file.
<pre><b> PrintWKICM</b>(R::AlgEtQOrd) -> MonStgElt</pre>
 Given an order $R$, returns a string that contains the data about the weak equivalence classes of $R$, sorted by multiplicator ring. In particular, the overorders of $R$ can be recovered from this string. Such a string can be easily printed to file. To load the string, after using `Read()` on the file, use the intrinsic `LoadWKICM`.
<pre><b> LoadWKICM</b>(str::MonStgElt) -> AlgEtQOrd</pre>
 Given a string produced with `PrintWKICM` it returns the corresponding order $R$ with populated attributes regarding overorders and weak equivalence classes. These can be recovered with the appropriate intrinsics.
