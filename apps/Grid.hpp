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
        extent = boundingBox.extent();
        this->boundingBox = boundingBox;
        cellSize = extent / Vector3(gridSize.x, gridSize.y, gridSize.z);
        grid.resize(gridSize.x * gridSize.y * gridSize.z);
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
        auto maxGridPosition = min(getGridPosition(box.maxCorner), gridSize - IVector3(1));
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
        gridPos.x = int(floor((position.x - origin.x) /cellSize.x ));
        gridPos.y = int(floor((position.y - origin.y) /cellSize.y ));
        gridPos.z = int(floor((position.z - origin.z) /cellSize.z ));
        return gridPos;
    }

    size_t getGridIndex(IVector3 gridPosition) const
    {
        // Wrap grid. Assumes size is a power of two.
        gridPosition.x &= gridSize.x - 1;
        gridPosition.y &= gridSize.y - 1;
        gridPosition.z &= gridSize.z - 1;
        return
            gridPosition.z*gridSize.y*gridSize.x +
            gridPosition.y*gridSize.x +
            gridPosition.x;
    }

    template<typename FT>
    void nodesIntersectingBoxDo(const AABox &box, FT &&aBlock)
    {
        auto minGridPosition = max(getGridPosition(box.minCorner), IVector3(0));
        auto maxGridPosition = min(getGridPosition(box.maxCorner), gridSize - IVector3(1));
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

        // Starting current cell
        auto currentCell = getGridPosition(startPosition);

        // Step sizes.
        int stepX = (ray.direction.x > 0) ? 1 : -1;
        int stepY = (ray.direction.y > 0) ? 1 : -1;
        int stepZ = (ray.direction.z > 0) ? 1 : -1;

        // Distance between cell boundaries.
        Scalar tDeltaX = ray.direction.x != 0
            ? cellSize.x / std::abs(ray.direction.x)
            : std::numeric_limits<Scalar>::infinity();

        Scalar tDeltaY = ray.direction.y != 0
            ? cellSize.y / std::abs(ray.direction.y)
            : std::numeric_limits<Scalar>::infinity();

        Scalar tDeltaZ = ray.direction.z != 0
            ? cellSize.z / std::abs(ray.direction.z)
            : std::numeric_limits<Scalar>::infinity();

        // Distance to first cell boundary.
        Scalar nextX = ray.direction.x > 0
            ? (currentCell.x + 1) * cellSize.x
            : currentCell.x * cellSize.x;

        Scalar nextY = ray.direction.y > 0
            ? (currentCell.y + 1) * cellSize.y
            : currentCell.y * cellSize.y;

        Scalar nextZ = ray.direction.z > 0
            ? (currentCell.z + 1) * cellSize.z
            : currentCell.z * cellSize.z;

        Scalar tMaxX = ray.direction.x != 0
            ? (nextX - startPosition.x) / ray.direction.x
            : std::numeric_limits<Scalar>::infinity();

        Scalar tMaxY = ray.direction.y != 0
            ? (nextY - startPosition.y) / ray.direction.y
            : std::numeric_limits<Scalar>::infinity();

        Scalar tMaxZ = ray.direction.z != 0
            ? (nextZ - startPosition.z) / ray.direction.z
            : std::numeric_limits<Scalar>::infinity();

        Scalar currentT = tEntry;
        while (currentT <= tExit)
        {
            auto currentCellIndex = getGridIndex(currentCell);
            //printf("%d %d %d\n", currentCell.x, currentCell.y, currentCell.z);
            auto &cell = grid[currentCellIndex];
            for(auto cellElement : cell)
                aBlock(cellElement, bestResult);
            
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
    Vector3 cellSize;
    IVector3 gridSize = IVector3(16, 16, 16);
    std::vector<std::vector<PayloadType>> grid;
};

} // End of namespace Molesim

#endif //MOLESIM_GRID_HPP