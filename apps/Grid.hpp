#ifndef MOLESIM_GRID_HPP
#define MOLESIM_GRID_HPP

#include "AABox.hpp"
#include "IVector3.hpp"
#include <assert.h>
#include <stdio.h>
#include <unordered_set>

namespace Molesim
{

/**
 * A grid spatial subdivision data structure. Based on the Acceleration Structure implemented by UDock2
 */
template<typename PT>
class Grid
{
public:
    typedef PT PayloadType;

    void setupForBoundingBox(const AABox &boundingBox)
    {
        origin = boundingBox.minCorner;
        Vector3 boundingBoxExtent = boundingBox.extent();
        auto maxExtent = std::max(boundingBoxExtent.x, std::max(boundingBoxExtent.y, boundingBoxExtent.z));

        extent = Vector3(maxExtent);
        this->boundingBox = boundingBox;
        cellSize = maxExtent / gridSize;
        grid.resize(gridSize * gridSize * gridSize);
    }

    void addPoint(const Vector3 &point, const PayloadType &payload)
    {
        auto gridPosition = getGridPosition(point);
        auto gridIndex = getGridIndex(gridPosition);
        assert(gridIndex < grid.size());
        grid[gridIndex].push_back(payload);
    }

    void addBoundingBox(const AABox &box, const PayloadType &payload)
    {
        auto minGridPosition = max(getGridPosition(box.minCorner), IVector3(0));
        auto maxGridPosition = min(getGridPosition(box.maxCorner), IVector3(gridSize - 1));
        //printf("boxMin: %f %f %f\n", box.minCorner.x, box.minCorner.y, box.minCorner.z);
        //printf("boxMax: %f %f %f\n", box.maxCorner.x, box.maxCorner.y, box.maxCorner.z);

        //printf("minGrid: %d %d %d\n", minGridPosition.x, minGridPosition.y, minGridPosition.z);
        //printf("maxGrid: %d %d %d\n", maxGridPosition.x, maxGridPosition.y, maxGridPosition.z);
        for(int x = minGridPosition.x; x <= maxGridPosition.x; ++x)
        {
            for(int y = minGridPosition.y; y <= maxGridPosition.y; ++y)
            {
                for(int z = minGridPosition.z; z <= maxGridPosition.z; ++z)
                {
                    auto currentCell = IVector3(x, y, z) ;
                    auto currentCellIndex = getGridIndex(currentCell);

                    grid[currentCellIndex].push_back(payload);
                }
            }
        }

    }

    void addSphere(const Vector3 &center, Scalar radius, const PayloadType &payload)
    {
        addBoundingBox(AABox(center - radius, center + radius), payload);
    }

    // Based on particle simulation samples
    // Ref: https://github.com/zchee/cuda-sample/blob/master/5_Simulations/particles/particles_kernel_impl.cuh#L109
    IVector3 getGridPosition(const Vector3 &position) const
    {
        IVector3 gridPos;
        gridPos.x = int(floor((position.x - origin.x) / cellSize));
        gridPos.y = int(floor((position.y - origin.y) / cellSize));
        gridPos.z = int(floor((position.z - origin.z) / cellSize));
        return gridPos;
    }

    size_t getGridIndex(IVector3 gridPosition) const
    {
        // Wrap grid. Assumes size is a power of two.
        gridPosition.x &= gridSize - 1;
        gridPosition.y &= gridSize - 1;
        gridPosition.z &= gridSize - 1;
        return
            gridPosition.z*gridSize*gridSize +
            gridPosition.y*gridSize +
            gridPosition.x;
    }

    template<typename FT>
    void nodesIntersectingBoxDo(const AABox &box, FT &&aBlock)
    {
        auto minGridPosition = max(getGridPosition(box.minCorner), IVector3(0));
        auto maxGridPosition = min(getGridPosition(box.maxCorner), IVector3(gridSize - 1));
        //printf("boxMin: %f %f %f\n", box.minCorner.x, box.minCorner.y, box.minCorner.z);
        //printf("boxMax: %f %f %f\n", box.maxCorner.x, box.maxCorner.y, box.maxCorner.z);

        //printf("minGrid: %d %d %d\n", minGridPosition.x, minGridPosition.y, minGridPosition.z);
        //printf("maxGrid: %d %d %d\n", maxGridPosition.x, maxGridPosition.y, maxGridPosition.z);
        std::unordered_set<PayloadType> visitedElements;

        for(int x = minGridPosition.x; x <= maxGridPosition.x; ++x)
        {
            for(int y = minGridPosition.y; y <= maxGridPosition.y; ++y)
            {
                for(int z = minGridPosition.z; z <= maxGridPosition.z; ++z)
                {
                    auto currentCell = IVector3(x, y, z) ;
                    auto currentCellIndex = getGridIndex(currentCell);

                    auto &cell = grid[currentCellIndex];
                    for(auto cellElement : cell)
                    {
                        auto it = visitedElements.find(cellElement);
                        if (it == visitedElements.end())
                        {
                            visitedElements.insert(cellElement);
                            aBlock(cellElement);
                        }
                    }
                }
            }
        }
    }

    template<typename FT>
    RayCastingBestResult firstLeavesIntersectingRayDo(const Ray3D &ray, FT &&aBlock)
    {
        RayCastingBestResult bestResult;

        Scalar tEntry;
        Scalar tExit;
        if(!boundingBox.bestIntersectionsWithRay(ray, tEntry, tExit))
            return bestResult;

        tEntry = std::max(Scalar(0.0), tEntry);
        Vector3 startPosition = ray.pointAtDistance(tEntry);
        //printf("tEntry %f tExit %f\n", tEntry, tExit);

        // Starting current cell
        auto currentCell = getGridPosition(startPosition);

        // Step sizes.
        int stepX = (ray.direction.x > 0) ? 1 : -1;
        int stepY = (ray.direction.y > 0) ? 1 : -1;
        int stepZ = (ray.direction.z > 0) ? 1 : -1;

        // Distance between cell boundaries.
        Scalar tDeltaX = ray.direction.x != 0
            ? cellSize / std::abs(ray.direction.x)
            : std::numeric_limits<Scalar>::infinity();

        Scalar tDeltaY = ray.direction.y != 0
            ? cellSize / std::abs(ray.direction.y)
            : std::numeric_limits<Scalar>::infinity();

        Scalar tDeltaZ = ray.direction.z != 0
            ? cellSize / std::abs(ray.direction.z)
            : std::numeric_limits<Scalar>::infinity();

        // Distance to first cell boundary.
        Scalar nextX = ray.direction.x > 0
            ? (currentCell.x + 1) * cellSize
            : currentCell.x * cellSize;

        Scalar nextY = ray.direction.y > 0
            ? (currentCell.y + 1) * cellSize
            : currentCell.y * cellSize;

        Scalar nextZ = ray.direction.z > 0
            ? (currentCell.z + 1) * cellSize
            : currentCell.z * cellSize;

        Scalar tMaxX = ray.direction.x != 0
            ? (nextX - ray.origin.x + origin.x)  / ray.direction.x
            : std::numeric_limits<Scalar>::infinity();

        Scalar tMaxY = ray.direction.y != 0
            ? (nextY - ray.origin.y + origin.y) / ray.direction.y
            : std::numeric_limits<Scalar>::infinity();

        Scalar tMaxZ = ray.direction.z != 0
            ? (nextZ - ray.origin.z + origin.z) / ray.direction.z
            : std::numeric_limits<Scalar>::infinity();

        Scalar currentT = tEntry;
        while (currentT <= tExit)
        {
            if(0 <= currentCell.x && currentCell.x < gridSize &&
               0 <= currentCell.y && currentCell.y < gridSize &&
               0 <= currentCell.z && currentCell.z < gridSize)
            {
                auto currentCellIndex = getGridIndex(currentCell);
                auto &cell = grid[currentCellIndex];
                for(auto cellElement : cell)
                    aBlock(cellElement, bestResult);
            }
            
            Scalar nextT = std::min(tMaxX, std::min(tMaxY, tMaxZ));
            if(bestResult.hasResult && bestResult.bestIntersectionDistance <= currentT)
                break;

            constexpr Scalar epsilon = Scalar(1e-6);

            if (tMaxX <= nextT + epsilon)
            {
                currentCell.x += stepX;
                tMaxX += tDeltaX;
            }

            if (tMaxY <= nextT + epsilon)
            {
                currentCell.y += stepY;
                tMaxY += tDeltaY;
            }

            if (tMaxZ <= nextT + epsilon)
            {
                currentCell.z += stepZ;
                tMaxZ += tDeltaZ;
            }

            currentT = nextT;
        }

        return bestResult;
    }

    AABox boundingBox;
    Vector3 origin;
    Vector3 extent;
    Scalar cellSize;
    int gridSize = 16;
    std::vector<std::vector<PayloadType>> grid;
};

} // End of namespace Molesim

#endif //MOLESIM_GRID_HPP