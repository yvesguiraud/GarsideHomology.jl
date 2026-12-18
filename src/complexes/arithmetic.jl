######################################
# Checked arithmetic on coefficients #
######################################

# In Julia, arithmetic operations on machine integers may overflow without raising an error, leading to potentially incorrect results. Here we use checked arithmetic operations, which raise an OverflowError instead.

# Returns a + b, raising an OverflowError if the result overflows the range of the integer type T
_checked_add(a::T, b::T) where {T <: Base.BitInteger} = Base.checked_add(a, b)
_checked_add(a, b) = a + b

# Returns a * b, raising an OverflowError if the result overflows the range of the integer type T
_checked_mul(a::T, b::T) where {T <: Base.BitInteger} = Base.checked_mul(a, b)
_checked_mul(a, b) = a * b
