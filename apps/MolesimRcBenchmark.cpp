#include "Simulation.hpp"
#include "Frustum.hpp"
#include <stdio.h>
#include <vector>
#include <utility>
#include <time.h>

#define STB_IMAGE_WRITE_IMPLEMENTATION
#include "stb_image_write.h"

using namespace Molesim;

// TODO: Use a performance counter in Windows.
double getCurrentTimeMicroseconds()
{
    struct timespec ts;
    if(clock_gettime(CLOCK_MONOTONIC, &ts) < 0)
        return 0.0;

    return ts.tv_sec*1000000.0 + ts.tv_nsec / 1000.0;

}

static int RandomAtomCounts[] = {
    2, 10, 50, 100,
    200, 300, 400, 500, 600, 700, 800, 900,
    1000, // 2000, 3000, 4000, 5000, 6000, 7000, 8000, 9000, 10000
};

static const int RenderIterationCount = 10;

int screenWidth = 30*16;
int screenHeight = 30*9;
size_t screenBufferPitch;
uint8_t *screenBuffer;
bool dumpFrames = false;

Frustum viewFrustum;
Frustum worldFrustum;

static SpatialSubdivisionAlgorithm SpatialSubdivisionAlgorithms[] = {
    SpatialSubdivisionAlgorithm::Naive,
    SpatialSubdivisionAlgorithm::Grid8,
    SpatialSubdivisionAlgorithm::Grid16,
    SpatialSubdivisionAlgorithm::Grid32,
    SpatialSubdivisionAlgorithm::KDTree,
    SpatialSubdivisionAlgorithm::Octree,
    SpatialSubdivisionAlgorithm::BottomUp_LBVH,
    SpatialSubdivisionAlgorithm::TopDown_LBVH,
    SpatialSubdivisionAlgorithm::SAH_BVH,
    SpatialSubdivisionAlgorithm::SAH_HLBVH
};

void renderScreen(const std::shared_ptr<Simulation> &simulation, const Vector3 &translation)
{
    RigidTransform translationTransform = RigidTransform::WithTranslation(translation);
    worldFrustum = viewFrustum.transformedWithMatrix(translationTransform.asMatrix());

    float inverseScreenWidth = 1.0f / screenWidth;
    float inverseScreenHeight = 1.0f / screenHeight;
    uint8_t *destinationRow = screenBuffer;
    for(int y = 0; y < screenHeight; ++y) {
        float beta = 1.0f - float(y) * inverseScreenHeight;
        uint32_t *rowPixels = reinterpret_cast<uint32_t*> (destinationRow);

        for(int x = 0; x < screenWidth; ++x) {
            float alpha = float(x) * inverseScreenWidth;

            Ray3D ray = worldFrustum.rayForNormalizedPoint(alpha, beta);
            auto rayResult = simulation->rayCast(ray);
            if(rayResult.hasResult)
            {
                float NdotV = max(0.0, -ray.direction.dot(rayResult.bestResultNormal));
                Vector4 color = (rayResult.bestResultColor*NdotV).colorSqrt();
                uint8_t r = color.x*255;
                uint8_t g = color.y*255;
                uint8_t b = color.z*255;
                uint8_t a = 0xff;
                rowPixels[x] = r | (g << 8) | (b << 16) | (a << 24);
            }
            else
            {
                rowPixels[x] = 0xff404040;
            }
        }
        
        destinationRow += screenBufferPitch;
    }
}

void dumpFrame(const char *frameName)
{
    stbi_write_png(frameName, screenWidth, screenHeight, 4, screenBuffer, screenBufferPitch);
}

std::pair<double, double> benchmarkAlgorithmWithSize(SpatialSubdivisionAlgorithm algorithm, int size)
{
    std::vector<double> iterationTimes;
    iterationTimes.push_back(10);
    iterationTimes.push_back(10);

    auto simulation = std::make_shared<Simulation> ();
    simulation->spatialSubdivisionAlgorithm = algorithm;
    simulation->createMoleculesWithRandomAtoms(size);
    printf("Benchmark with size %d\n", size);
    for(size_t i = 0; i < RenderIterationCount; ++i)
    {
        auto alpha = float(i) / float(RenderIterationCount);

        auto startTime = getCurrentTimeMicroseconds();
        renderScreen(simulation, mix(Vector3(0, 0, -20), Vector3(0, 0, 20), alpha));
        auto endTime = getCurrentTimeMicroseconds();

        auto deltaTime = endTime - startTime;
        iterationTimes.push_back(deltaTime);

        if(dumpFrames)
        {
            char nameBuffer[256];
            snprintf(nameBuffer, sizeof(nameBuffer), "%s-%d-%d.png", spatialSubdivisionAlgorithmToString(algorithm), size, (int)i);
            dumpFrame(nameBuffer);
        }
            
    }

    // Average time.
    double timeSum = 0.0;
    for(auto time : iterationTimes)
        timeSum += time;
    double averageTime = timeSum / iterationTimes.size();

    // Std
    double s2 = 0;
    for(auto time : iterationTimes)
    {
        auto delta = time - averageTime;
        s2 += delta*delta;
    }
    s2 /= iterationTimes.size() - 1;
    double std = sqrt(s2);

    return std::make_pair(averageTime, std);
}


void benchmarkAlgorithm(FILE *results, SpatialSubdivisionAlgorithm algorithm)
{
    std::vector<double> averageTimes;
    std::vector<double> stdTimes;
    printf("Benchmark %s\n", spatialSubdivisionAlgorithmToString(algorithm));
    for(int N : RandomAtomCounts)
    {
        auto averageAndStd = benchmarkAlgorithmWithSize(algorithm, N);
        averageTimes.push_back(averageAndStd.first);
        stdTimes.push_back(averageAndStd.second);
    }

    // Average times
    fprintf(results, "%s", spatialSubdivisionAlgorithmToString(algorithm));
    for(auto average : averageTimes)
        fprintf(results, ",%f", average);
    fprintf(results, "\n");

    // Std times.
    fprintf(results, "%s Std", spatialSubdivisionAlgorithmToString(algorithm));
    for(auto std : stdTimes)
        fprintf(results, ",%f", std);
    fprintf(results, "\n");
}

int main(int argc, const char **argv)
{

    for(int i = 1; i < argc; ++i) 
    {
        if(!strcmp(argv[i], "-dump-frames"))
        {
            dumpFrames = true;
        }
    }

    FILE *results = fopen("rc-benchmark-results.csv", "wb");
    if(!results)
    {
        perror("Failed to open benchmark-results.csv");
        return 1;
    }

    // Header
    fprintf(results, "Algorithm");
    for(auto N : RandomAtomCounts)
        fprintf(results, ",%d", N);
    fprintf(results, "\n");

    screenBufferPitch = screenWidth*4;
    screenBuffer = reinterpret_cast<uint8_t*> (malloc(screenBufferPitch * screenHeight));
    viewFrustum.makePerspective(60, float(screenWidth) / float(screenHeight), 0.1, 1000.0);

    // Per algorithm benchmark
    for(auto algorithm: SpatialSubdivisionAlgorithms)
        benchmarkAlgorithm(results, algorithm);

    free(screenBuffer);
    fclose(results);
    return 0;
}
