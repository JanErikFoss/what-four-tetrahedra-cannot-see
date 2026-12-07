using LinearAlgebra

# The three perfect matchings of the other four tetrahedron labels.
function pairings(i)
    a, b, c, d = filter(!=(i), 1:5)
    [((a,b),(c,d)), ((a,c),(b,d)), ((a,d),(b,c))]
end

match_key(matching) = Tuple(sort([minmax(edge...) for edge in matching]))
permutations_of(xs) = isempty(xs) ? [Int[]] :
    [[x; p] for x in xs for p in permutations_of(filter(!=(x), xs))]
perm_sign(p) = iseven(count(p[i] > p[j] for i in 1:5 for j in i+1:5)) ? 1 : -1

const SHAPE = (3, 3, 3, 3, 3)
const WORDS = CartesianIndices(SHAPE)
const INDEX = LinearIndices(SHAPE)

function pairing_actions()
    keys = [match_key.(pairings(i)) for i in 1:5]
    [
        begin
            leg = [[findfirst(==(match_key(map(e -> map(j -> p[j], e), matching))),
                keys[p[i]]) for matching in pairings(i)] for i in 1:5]
            inverse = invperm(p)
            columns = [INDEX[ntuple(i -> leg[inverse[i]][word[inverse[i]]], 5)...]
                       for word in WORDS]
            (; columns, sign=perm_sign(p))
        end
        for p in permutations_of(collect(1:5))
    ]
end

# Integer/rational Gaussian elimination, returning pivot columns.
function pivot_columns(matrix)
    a = Rational{BigInt}.(matrix)
    pivots = Int[]
    for col in axes(a, 2)
        row = length(pivots) + 1
        row > size(a, 1) && break
        pivot = findfirst(i -> !iszero(a[i,col]), row:size(a, 1))
        isnothing(pivot) && continue
        k = row + pivot - 1
        a[row,:], a[k,:] = a[k,:], a[row,:]
        a[row,col:end] ./= a[row,col]
        for i in row+1:size(a, 1)
            iszero(a[i,col]) && continue
            a[i,col:end] .-= a[i,col] .* a[row,col:end]
        end
        push!(pivots, col)
    end
    pivots
end

function basis_columns(candidates)
    pivots = pivot_columns(integer_gram(candidates))
    candidates[:,pivots]
end

function integer_gram(matrix)
    # Gram and column ranks coincide over the rationals. Bound every
    # accumulated entry before using machine integers for the product.
    bound = big(size(matrix, 1)) * big(maximum(abs, matrix))^2
    safe = bound <= typemax(Int) ? matrix : big.(matrix)
    safe' * safe
end

function signed_orbits(actions, n)
    seen = falses(length(WORDS))
    columns = Vector{Int}[]
    for source in 1:length(WORDS)
        seen[source] && continue
        column = zeros(Int, length(WORDS))
        for action in actions
            target = action.columns[source]
            seen[target] = true
            column[target] += action.sign^n
        end
        !iszero(column) && push!(columns, column)
    end
    reduce(hcat, columns)
end

function trace_rank(basis, k)
    retained = 3^k
    tensors = [reshape(v, retained, :) for v in eachcol(basis)]
    columns = [vec(x * y') for x in tensors for y in tensors]
    matrix = reduce(hcat, columns)
    length(pivot_columns(integer_gram(matrix)))
end

function verify()
    actions = pairing_actions()
    project_e = 3Matrix{Int}(I, 3, 3) - ones(Int, 3, 3)
    all_e = reduce(kron, fill(project_e, 5))

    spinhalf = basis_columns(all_e * signed_orbits(actions, 1))
    spinone = basis_columns(signed_orbits(actions, 2))
    for (spin, basis, dim, ranks) in (
        ("1/2", spinhalf, 2, [1, 3, 4, 4, 4]),
        ("1", spinone, 7, [2, 10, 39, 45, 49]),
    )
        observed = [[trace_rank(basis, k) for k in 1:4]; size(basis, 2)^2]
        @assert size(basis, 2) == dim && observed == ranks
        println("spin ", spin, " | dimension ", dim, " | marginal ranks ", observed)
    end

    plane = basis_columns(all_e * spinone)
    @assert size(plane, 2) == 2
    line = ones(Int, length(WORDS))
    @assert iszero(line' * plane)
    for b in eachcol(plane), site in 1:5
        axes_order = (filter(!=(site), 1:5)..., site)
        flatten(v) = reshape(permutedims(reshape(v, SHAPE), axes_order), 81, 3)
        @assert iszero(flatten(line) * flatten(b)')
    end
    println("Both basis coherences vanish on tracing out each of the five tetrahedra.")
end

verify()
