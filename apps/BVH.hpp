#ifndef MOLESIM_BVH_HPP
#define MOLESIM_BVH_HPP

#include "AABox.hpp"
#include <stdint.h>
#include <algorithm>
#include <memory>
#include <functional>
#include <vector>

namespace Molesim
{
/**
 * Implementation from https://www.forceflow.be/2013/10/07/morton-encodingdecoding-through-bit-interleaving-implementations/ [January 2026]
 */
inline uint64_t morton_splitBy3(unsigned int a){
    uint64_t x = a & 0x1fffff; // we only look at the first 21 bits
    x = (x | x << 32) & 0x1f00000000ffff; // shift left 32 bits, OR with self, and 00011111000000000000000000000000000000001111111111111111
    x = (x | x << 16) & 0x1f0000ff0000ff; // shift left 32 bits, OR with self, and 00011111000000000000000011111111000000000000000011111111
    x = (x | x << 8) & 0x100f00f00f00f00f; // shift left 32 bits, OR with self, and 0001000000001111000000001111000000001111000000001111000000000000
    x = (x | x << 4) & 0x10c30c30c30c30c3; // shift left 32 bits, OR with self, and 0001000011000011000011000011000011000011000011000011000100000000
    x = (x | x << 2) & 0x1249249249249249;
    return x;
}

/**
 * Morton encoding from: https://www.forceflow.be/2013/10/07/morton-encodingdecoding-through-bit-interleaving-implementations/ [January 2026]
 */
inline uint64_t mortonEncode(unsigned int x, unsigned int y, unsigned int z){
    uint64_t answer = 0;
    answer |= morton_splitBy3(x) | morton_splitBy3(y) << 1 | morton_splitBy3(z) << 2;
    return answer;
}

template<typename PT>
struct BoundingVolumeHierarchyNode
{
    bool isLeaf = false;
    float surfaceArea = 0;
    float volumeValue = 0;
    AABox volume;
    std::shared_ptr<BoundingVolumeHierarchyNode<PT>> leftChild;
    std::shared_ptr<BoundingVolumeHierarchyNode<PT>> rightChild;
    
    PT payload;
    uint64_t mortonCode = 0;
    
    template<typename FT>
    void leavesIntersectingBoxDo(const AABox &box, FT &&aBlock)
    {
        if(!volume.hasIntersectionWithBox(box))
            return;
        
        if(isLeaf)
        {
            return aBlock(payload);
        }
        else
        {
            if(leftChild)
                leftChild->leavesIntersectingBoxDo(box, aBlock);
            if(rightChild)
                rightChild->leavesIntersectingBoxDo(box, aBlock);
        }
    }

    template<typename FT>
    void leavesIntersectingRayDo(const Ray3D &ray, FT &&aBlock)
    {
        if(!volume.hasIntersectionWithRay(ray))
            return;
        
        if(isLeaf)
        {
            return aBlock(payload);
        }
        else
        {
            if(leftChild)
                leftChild->leavesIntersectingRayDo(ray, aBlock);

            if(rightChild)
                rightChild->leavesIntersectingRayDo(ray, aBlock);
        }
    }

    //RayCastingBestResult bestResult;
    template<typename FT>
    void firstLeavesIntersectingRayDo(const Ray3D &ray, RayCastingBestResult &bestResult, FT &&aBlock)
    {
        RayCastingBestResult valueResult = volume.bestIntersectionWithRay(ray);
        if(!valueResult.hasResult
            || (bestResult.hasResult && valueResult.bestIntersectionDistance > bestResult.bestIntersectionDistance))
            return;
        
        if(isLeaf)
        {
            return aBlock(payload, bestResult);
        }
        else
        {
            auto leftChildIntersection = leftChild->volume.bestIntersectionWithRay(ray);
            auto rightChildIntersection = rightChild->volume.bestIntersectionWithRay(ray);
            if(leftChildIntersection.hasResult && rightChildIntersection.hasResult){
                if(leftChildIntersection.bestIntersectionDistance < rightChildIntersection.bestIntersectionDistance)
                {
                    leftChild->firstLeavesIntersectingRayDo(ray, bestResult, aBlock);
                    rightChild->firstLeavesIntersectingRayDo(ray, bestResult, aBlock);
                }
                else
                {
                    rightChild->firstLeavesIntersectingRayDo(ray, bestResult, aBlock);
                    leftChild->firstLeavesIntersectingRayDo(ray, bestResult, aBlock);
                }
            }
            else if(leftChildIntersection.hasResult)
            {
                leftChild->firstLeavesIntersectingRayDo(ray, bestResult, aBlock);
            }
            else if(rightChildIntersection.hasResult)
            {
                rightChild->firstLeavesIntersectingRayDo(ray, bestResult, aBlock);
            }

        }
    }
};

template<typename PT>
class BoundingVolumeHierachy
{
public:
    typedef PT PayloadType;
    typedef BoundingVolumeHierarchyNode<PT> NodeType;
    typedef std::shared_ptr<BoundingVolumeHierarchyNode<PT>> NodePtrType;

    NodePtrType rootNode;

    template<typename FT>
    void leavesIntersectingBoxDo(const AABox &box, FT &&aBlock)
    {
        if(!rootNode)
            return;

        rootNode->leavesIntersectingBoxDo(box, aBlock);
    }

    template<typename FT>
    RayCastingBestResult firstLeavesIntersectingRayDo(const Ray3D &ray, FT &&aBlock)
    {
        RayCastingBestResult bestResult;
        if(!rootNode)
            return bestResult;

        rootNode->firstLeavesIntersectingRayDo(ray, bestResult, aBlock);
        return bestResult;
    }

    template<typename FT>
    void leavesIntersectingRayDo(const Ray3D &ray, FT &&aBlock)
    {
        if(!rootNode)
            return;

        rootNode->leavesIntersectingRayDo(ray, aBlock);
    }

    void sortWithMortonCode(std::vector<NodePtrType> &bvhLeaves)
    {
        AABox treeBox = AABox::Empty();
        for(auto &leaf : bvhLeaves)
            treeBox.insertBox(leaf->volume);
        
        auto bitRange = (1<<21) - 1;
        auto extentReciprocal = treeBox.extent().reciprocal();
        for(auto &leaf : bvhLeaves)
        {
            auto center = leaf->volume.center();
            auto centerNormalized = (center - treeBox.minCorner)*extentReciprocal;

            //printf("centerNormalized: %f %f %f\n", centerNormalized.x, centerNormalized.y, centerNormalized.z);
            unsigned int bitX = (unsigned int)(centerNormalized.x*bitRange);
            unsigned int bitY = (unsigned int)(centerNormalized.y*bitRange);
            unsigned int bitZ = (unsigned int)(centerNormalized.z*bitRange);

            //printf("bit: %d %d %d\n", bitX, bitY, bitZ);
            leaf->mortonCode = mortonEncode(bitX, bitY, bitZ);

            //printf("morton code: %lu\n", leaf->mortonCode);
        }
        
        std::sort(bvhLeaves.begin(), bvhLeaves.end(), [](const NodePtrType &a, const NodePtrType &b){
            return a->mortonCode < b->mortonCode;
        });
    }

    void buildBottomUp_LBVH(std::vector<NodePtrType> bvhLeaves)
    {
        sortWithMortonCode(bvhLeaves);
        constructBottomUpTopology(bvhLeaves);
    }

    void buildTopDown_LBVH(std::vector<NodePtrType> bvhLeaves)
    {
        sortWithMortonCode(bvhLeaves);
        rootNode = buildLBVHTopDownNode(bvhLeaves);

    }

    void buildHybridTopDown(std::vector<NodePtrType> bvhLeaves)
    {
        sortWithMortonCode(bvhLeaves);
        rootNode = buildHybridSAHTopDownNode(bvhLeaves);

    }

    NodePtrType buildHybridSAHTopDownNode(std::vector<NodePtrType> bvhLeaves)
    {
        if(bvhLeaves.empty())
            return nullptr;
        else if(bvhLeaves.size() == 1)
            return bvhLeaves.front();

        // Compute the leaves bounding box.
        auto bvhLeavesBoundingBox = AABox::Empty();
        for(auto &leaf : bvhLeaves)
            bvhLeavesBoundingBox.insertBox(leaf->volume);

        // Use the SAH
        size_t splitIndex = computeSAHSplitIndex(bvhLeaves, bvhLeavesBoundingBox.area()).first;
        //printf("greatestAxisIndex %d split %zu\n", greatestAxisIndex, splitIndex);
        //printf("%zu split index %zu\n", bvhLeaves.size(), splitIndex);

        // Split the nodes along the selected index.
        std::vector<NodePtrType> leftNodes = std::vector<NodePtrType>(bvhLeaves.begin(), bvhLeaves.begin() + splitIndex);
        std::vector<NodePtrType> rightNodes = std::vector<NodePtrType>(bvhLeaves.begin() + splitIndex, bvhLeaves.end());
        assert(leftNodes.size() + rightNodes.size() == bvhLeaves.size());
        //printf("%zu left %zu right %zu\n", bvhLeaves.size(), leftNodes.size(), rightNodes.size());

        // Create the inner node.
        auto innerNode = std::make_shared<NodeType> ();
        innerNode->volume = bvhLeavesBoundingBox;
        innerNode->surfaceArea = bvhLeavesBoundingBox.area();
        innerNode->leftChild = buildHybridSAHTopDownNode(leftNodes);
        innerNode->rightChild = buildHybridSAHTopDownNode(rightNodes);
        return innerNode;
    }

    NodePtrType buildLBVHTopDownNode(const std::vector<NodePtrType> &bvhLeaves)
    {
        if(bvhLeaves.empty())
            return nullptr;
        else if(bvhLeaves.size() == 1)
            return bvhLeaves.front();

        // Compute the leaves bounding box.
        auto bvhLeavesBoundingBox = AABox::Empty();
        for(auto &leaf : bvhLeaves)
            bvhLeavesBoundingBox.insertBox(leaf->volume);


        size_t splitIndex = bvhLeaves.size() / 2;
        // Split the nodes along the selected index.
        std::vector<NodePtrType> leftNodes = std::vector<NodePtrType>(bvhLeaves.begin(), bvhLeaves.begin() + splitIndex);
        std::vector<NodePtrType> rightNodes = std::vector<NodePtrType>(bvhLeaves.begin() + splitIndex, bvhLeaves.end());
        assert(leftNodes.size() + rightNodes.size() == bvhLeaves.size());

        // Create the inner node.
        auto innerNode = std::make_shared<NodeType> ();
        innerNode->volume = bvhLeavesBoundingBox;
        innerNode->surfaceArea = bvhLeavesBoundingBox.area();
        innerNode->leftChild = buildLBVHTopDownNode(leftNodes);
        innerNode->rightChild = buildLBVHTopDownNode(rightNodes);
        return innerNode;
    }


    void buildSAHTopDown(std::vector<NodePtrType> bvhLeaves)
    {
        rootNode = buildSAHTopDownNode(bvhLeaves);
    }

    
    NodePtrType buildSAHTopDownNode(std::vector<NodePtrType> bvhLeaves)
    {
        if(bvhLeaves.empty())
            return nullptr;
        else if(bvhLeaves.size() == 1)
            return bvhLeaves.front();

        // Compute the leaves bounding box.
        auto bvhLeavesBoundingBox = AABox::Empty();
        for(auto &leaf : bvhLeaves)
            bvhLeavesBoundingBox.insertBox(leaf->volume);

        // Split at every axis
        size_t bestSplitIndex = 0;
        size_t bestSplitIndexAxis = 0;
        Scalar bestSplitIndexCost = ScalarPositiveInfinity;
        for(size_t axisIndex = 0; axisIndex < 3; ++axisIndex)
        {
            // Sort the nodes along the axis.
            std::sort(bvhLeaves.begin(), bvhLeaves.end(), [&](const NodePtrType &a, const NodePtrType &b) {
                auto leftCenter = a->volume.center();
                auto rightCenter = b->volume.center();
                return leftCenter.elements[axisIndex] < rightCenter.elements[axisIndex];
            });

            // Use the SAH
            auto splitIndexAndCost = computeSAHSplitIndex(bvhLeaves, bvhLeavesBoundingBox.area());
            if(splitIndexAndCost.second < bestSplitIndexCost)
            {
                bestSplitIndexAxis = axisIndex;
                bestSplitIndex = splitIndexAndCost.first;
                bestSplitIndexCost = splitIndexAndCost.second;
            }
        }

        // Sort along the best axis.
        std::sort(bvhLeaves.begin(), bvhLeaves.end(), [&](const NodePtrType &a, const NodePtrType &b) {
            auto leftCenter = a->volume.center();
            auto rightCenter = b->volume.center();
            return leftCenter.elements[bestSplitIndexAxis] < rightCenter.elements[bestSplitIndexAxis];
        });

        //printf("%zu %zu\n", bestSplitIndexAxis, bestSplitIndex);

        // Split the nodes along the selected index.
        std::vector<NodePtrType> leftNodes = std::vector<NodePtrType>(bvhLeaves.begin(), bvhLeaves.begin() + bestSplitIndex);
        std::vector<NodePtrType> rightNodes = std::vector<NodePtrType>(bvhLeaves.begin() + bestSplitIndex, bvhLeaves.end());
        assert(leftNodes.size() + rightNodes.size() == bvhLeaves.size());
        //printf("%zu left %zu right %zu\n", bvhLeaves.size(), leftNodes.size(), rightNodes.size());

        // Create the inner node.
        auto innerNode = std::make_shared<NodeType> ();
        innerNode->volume = bvhLeavesBoundingBox;
        innerNode->surfaceArea = bvhLeavesBoundingBox.area();
        innerNode->leftChild = buildSAHTopDownNode(leftNodes);
        innerNode->rightChild = buildSAHTopDownNode(rightNodes);
        return innerNode;
    }

    Scalar computeSAHSplitCost(const std::vector<NodePtrType> &bvhLeaves, Scalar totalArea, size_t splitIndex)
    {
        Scalar leftArea = 0;
        size_t leftLeaves = 0;
        Scalar rightArea = 0;
        size_t rightLeaves = 0;
        for(size_t i = 0; i < bvhLeaves.size(); ++i)
        {
            Scalar leafArea = bvhLeaves[i]->surfaceArea;
            if(i < splitIndex)
            {
                leftArea += leafArea;
                ++leftLeaves;
            }
            else
            {
                rightArea += leafArea;
                ++rightLeaves;
            }
        }
        return leftArea / totalArea * leftLeaves + rightArea / totalArea * rightLeaves;
    }

    std::pair<size_t, Scalar> computeSAHSplitIndex(const std::vector<NodePtrType> &bvhLeaves, Scalar totalArea)
    {
        // If small or greater, split in the middle.
        if(bvhLeaves.size() <= 2 /*|| bvhLeaves.size() >= 1000*/) {
            size_t splitIndex = bvhLeaves.size() / 2;
            Scalar splitCost = computeSAHSplitCost(bvhLeaves, totalArea, splitIndex);
            return std::make_pair(splitIndex, splitCost);
        }

        // Make sure we start with at least one.
        size_t bestSplitIndex = 0;
        Scalar bestSplitIndexCost = ScalarPositiveInfinity;
        for(size_t i = 1; i < bvhLeaves.size(); ++i)
        {
            Scalar cost = computeSAHSplitCost(bvhLeaves, totalArea, i);
            if(cost < bestSplitIndexCost)
            {
                bestSplitIndex = i;
                bestSplitIndexCost = cost;
            }
        }

        //printf("%f split index %zu\n", bestSplitIndexCost, bestSplitIndex);
        return std::make_pair(bestSplitIndex, bestSplitIndexCost);
    }

    void buildSVHTopDown(std::vector<NodePtrType> bvhLeaves)
    {
        rootNode = buildSVHTopDownNode(bvhLeaves);
    }
    
    NodePtrType buildSVHTopDownNode(std::vector<NodePtrType> bvhLeaves)
    {
        if(bvhLeaves.empty())
            return nullptr;
        else if(bvhLeaves.size() == 1)
            return bvhLeaves.front();

        // Compute the leaves bounding box.
        auto bvhLeavesBoundingBox = AABox::Empty();
        for(auto &leaf : bvhLeaves)
            bvhLeavesBoundingBox.insertBox(leaf->volume);

        // Split at every axis
        size_t bestSplitIndex = 0;
        size_t bestSplitIndexAxis = 0;
        Scalar bestSplitIndexCost = ScalarPositiveInfinity;
        for(size_t axisIndex = 0; axisIndex < 3; ++axisIndex)
        {
            // Sort the nodes along the axis.
            std::sort(bvhLeaves.begin(), bvhLeaves.end(), [&](const NodePtrType &a, const NodePtrType &b) {
                auto leftCenter = a->volume.center();
                auto rightCenter = b->volume.center();
                return leftCenter.elements[axisIndex] < rightCenter.elements[axisIndex];
            });

            // Use the SAH
            auto splitIndexAndCost = computeSVHSplitIndex(bvhLeaves, bvhLeavesBoundingBox.volume());
            if(splitIndexAndCost.second < bestSplitIndexCost)
            {
                bestSplitIndexAxis = axisIndex;
                bestSplitIndex = splitIndexAndCost.first;
                bestSplitIndexCost = splitIndexAndCost.second;
            }
        }

        // Sort along the best axis.
        std::sort(bvhLeaves.begin(), bvhLeaves.end(), [&](const NodePtrType &a, const NodePtrType &b) {
            auto leftCenter = a->volume.center();
            auto rightCenter = b->volume.center();
            return leftCenter.elements[bestSplitIndexAxis] < rightCenter.elements[bestSplitIndexAxis];
        });

        //printf("%zu %zu\n", bestSplitIndexAxis, bestSplitIndex);

        // Split the nodes along the selected index.
        std::vector<NodePtrType> leftNodes = std::vector<NodePtrType>(bvhLeaves.begin(), bvhLeaves.begin() + bestSplitIndex);
        std::vector<NodePtrType> rightNodes = std::vector<NodePtrType>(bvhLeaves.begin() + bestSplitIndex, bvhLeaves.end());
        assert(leftNodes.size() + rightNodes.size() == bvhLeaves.size());
        //printf("%zu left %zu right %zu\n", bvhLeaves.size(), leftNodes.size(), rightNodes.size());

        // Create the inner node.
        auto innerNode = std::make_shared<NodeType> ();
        innerNode->volume = bvhLeavesBoundingBox;
        innerNode->volumeValue = bvhLeavesBoundingBox.volume();
        innerNode->leftChild = buildSVHTopDownNode(leftNodes);
        innerNode->rightChild = buildSVHTopDownNode(rightNodes);
        return innerNode;
    }

    Scalar computeSVHSplitCost(const std::vector<NodePtrType> &bvhLeaves, Scalar totalVolume, size_t splitIndex)
    {
        Scalar leftVolume = 0;
        size_t leftLeaves = 0;
        Scalar rightVolume = 0;
        size_t rightLeaves = 0;
        for(size_t i = 0; i < bvhLeaves.size(); ++i)
        {
            Scalar leafVolume = bvhLeaves[i]->volumeValue;
            if(i < splitIndex)
            {
                leftVolume += leafVolume;
                ++leftLeaves;
            }
            else
            {
                rightVolume += leafVolume;
                ++rightLeaves;
            }
        }
        return leftVolume / totalVolume * leftLeaves + rightVolume / totalVolume * rightLeaves;
    }

    std::pair<size_t, Scalar> computeSVHSplitIndex(const std::vector<NodePtrType> &bvhLeaves, Scalar totalVolume)
    {
        // If small or greater, split in the middle.
        if(bvhLeaves.size() <= 2 /*|| bvhLeaves.size() >= 1000*/) {
            size_t splitIndex = bvhLeaves.size() / 2;
            Scalar splitCost = computeSVHSplitCost(bvhLeaves, totalVolume, splitIndex);
            return std::make_pair(splitIndex, splitCost);
        }

        // Make sure we start with at least one.
        size_t bestSplitIndex = 0;
        Scalar bestSplitIndexCost = ScalarPositiveInfinity;
        for(size_t i = 1; i < bvhLeaves.size(); ++i)
        {
            Scalar cost = computeSVHSplitCost(bvhLeaves, totalVolume, i);
            if(cost < bestSplitIndexCost)
            {
                bestSplitIndex = i;
                bestSplitIndexCost = cost;
            }
        }

        //printf("%f split index %zu\n", bestSplitIndexCost, bestSplitIndex);
        return std::make_pair(bestSplitIndex, bestSplitIndexCost);
    }

    void constructBottomUpTopology(const std::vector<NodePtrType> &leaves)
    {
        std::vector<NodePtrType> nodes;
        nodes.reserve(leaves.size()*2);
        for(auto leaf : leaves)
            nodes.push_back(leaf);

        size_t sourceIndex = 0;
        while(sourceIndex + 1 < nodes.size())
        {
            size_t leftNodeIndex = sourceIndex;
            size_t rightNodeIndex = sourceIndex + 1;
            auto &leftNode = nodes[leftNodeIndex];
            auto &rightNode = nodes[rightNodeIndex];

            auto volume = leftNode->volume;
            volume.insertBox(rightNode->volume);

            auto innerNode = std::make_shared<NodeType> ();
            innerNode->volume = volume;
            innerNode->leftChild = leftNode;
            innerNode->rightChild = rightNode;

            nodes.push_back(innerNode);
            sourceIndex += 2;
        }

        if(!nodes.empty())
            rootNode = nodes.back();
    }

};

} // End of namespace Molesim

#endif // MOLESIM_BVH_HPP
