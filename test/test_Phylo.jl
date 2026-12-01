# SPDX-License-Identifier: BSD-2-Clause

module TestPhylo
using Test
using Phylo
using Random

@testset "Deprecations" begin
    t = NamedTree()
    @test_deprecated name = addnode!(t)
    @test_deprecated addnode!(t, "Second")
    @test_deprecated addbranch!(t, name, "Second")
    @test_deprecated branch!(t, name)
    @test nleaves(t) == 2
    @test nroots(t) == 1
    @test nbranches(t) == 2
    @test_deprecated treeiter(t)
    @test_deprecated treenameiter(t)
end

# The number of nodes in the clade below `node`, `node` included
cladesize(tree, node) = length(getdescendants(tree, node)) + 1

# The greatest height in the clade below `node`, `node` included
function cladeheight(tree, node)
    return maximum(n -> getheight(tree, n), [node; getdescendants(tree, node)])
end

# Whether the children of every internal node of `tree` are in order of `key`
function childrensorted(key, tree; rev)
    return all(getinternalnodes(tree)) do node
        return issorted([key(tree, child) for child in getchildren(tree, node)],
                        rev = rev)
    end
end

@testset "Sort $TreeType" for TreeType in [
                                  RootedTree,
                                  Phylo.LTD{OneRoot, Float64}
                              ]
    tree = rand(Nonultrametric{TreeType}(100))
    @test validate!(deepcopy(tree))
    order = getleafnames(tree, inorder)
    for rev in (false, true)
        bylength = sort(tree, rev = rev)
        bysize = sort(tree, uselength = false, rev = rev)
        @test childrensorted(cladeheight, bylength, rev = rev)
        @test childrensorted(cladesize, bysize, rev = rev)
    end
    @test getleafnames(tree, inorder) == order
    t2 = sort(tree)
    leaves = getleaves(t2, inorder)
    @test maximum(getheight.(Ref(t2), leaves)) == getheight(t2, leaves[end])
    @test sort!(tree, rev = true) === tree
    @test childrensorted(cladeheight, tree, rev = true)
end

end
