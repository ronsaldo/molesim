#include "Simulation.hpp"
#include <stdio.h>
#include <vector>
#include <string>

using namespace Molesim;

void printHelp()
{
    printf("Molesim <options> <molecule-files>");
}

void printVersion()
{
    printf("Molesim version 0.1");
}

int main(int argc, const char **argv)
{
    std::vector<std::string> moleculeFileNames;
    SpatialSubdivisionAlgorithm spatialSubdivisionAlgorithm = SpatialSubdivisionAlgorithm::SAH_HLBVH;
    size_t simulationIterationCount = 1000;
    bool performEnergyOptimizations = false;
    size_t randomAtomCount = 0;

    for(int i = 1; i < argc; ++i)
    {
        auto arg = argv[i];
        if(*arg == '-')
        {
            if(!strcmp(arg, "-help"))
            {
                printHelp();
                return 0;
            }
            else if(!strcmp(arg, "-version"))
            {
                printVersion();
                return 0;
            }
            else if(!strcmp(arg, "-iterations"))
            {
                simulationIterationCount = atoi(argv[++i]);
            }
            else if(!strcmp(arg, "-optimize-energy"))
            {
                performEnergyOptimizations = true;
            }
            else if(!strcmp(arg, "-naive"))
            {
                spatialSubdivisionAlgorithm = SpatialSubdivisionAlgorithm::Naive;
            }
            else if(!strcmp(arg, "-grid-8"))
            {
                spatialSubdivisionAlgorithm = SpatialSubdivisionAlgorithm::Grid8;
            }
            else if(!strcmp(arg, "-grid-16"))
            {
                spatialSubdivisionAlgorithm = SpatialSubdivisionAlgorithm::Grid16;
            }
            else if(!strcmp(arg, "-grid-32"))
            {
                spatialSubdivisionAlgorithm = SpatialSubdivisionAlgorithm::Grid32;
            }
            else if(!strcmp(arg, "-kd-tree"))
            {
                spatialSubdivisionAlgorithm = SpatialSubdivisionAlgorithm::KDTree;
            }
            else if(!strcmp(arg, "-octree"))
            {
                spatialSubdivisionAlgorithm = SpatialSubdivisionAlgorithm::Octree;
            }
            else if(!strcmp(arg, "-sah-bvh"))
            {
                spatialSubdivisionAlgorithm = SpatialSubdivisionAlgorithm::SAH_BVH;
            }
            else if(!strcmp(arg, "-hybrid-bvh"))
            {
                spatialSubdivisionAlgorithm = SpatialSubdivisionAlgorithm::SAH_HLBVH;
            }
            else if(!strcmp(arg, "-bottom-up-lbvh"))
            {
                spatialSubdivisionAlgorithm = SpatialSubdivisionAlgorithm::BottomUp_LBVH;
            }
            else if(!strcmp(arg, "-random-atoms"))
            {
                randomAtomCount = atoi(argv[++i]);
            }
            else
            {
                printHelp();
                return 1;
            }
        }
        else
        {
            moleculeFileNames.push_back(arg);
        }
    }

    auto simulation = std::make_shared<Simulation> ();
    simulation->spatialSubdivisionAlgorithm = spatialSubdivisionAlgorithm;
    initializeAtomColorConventions();
    if(moleculeFileNames.empty())
    {
        if(randomAtomCount > 0)
        {
            simulation->createMoleculesWithRandomAtoms(randomAtomCount);
        }
        else
        {
            {
                auto firstMolecule = std::make_shared<Molecule> ();
                firstMolecule->createFirstTestMolecule(spatialSubdivisionAlgorithm);
                simulation->molecules.push_back(firstMolecule);
            }

            {
                auto secondMolecule = std::make_shared<Molecule> ();
                secondMolecule->createSecondTestMolecule(spatialSubdivisionAlgorithm);
                simulation->molecules.push_back(secondMolecule);
            }
        }
    }
    else
    {
        for(auto &fileName : moleculeFileNames)
        {
            auto molecule = loadMolecule(fileName);
            if(!molecule)
                return 1;
            molecule->prepareForSimulation(spatialSubdivisionAlgorithm);
            simulation->molecules.push_back(molecule);
        }
    }

    for(size_t i = 0; i < simulationIterationCount; ++i)
    {
        const auto SimulationTimeStep = 1.0f / 60.0f;
        printf("Simulation iteration %zu\n", i);
        simulation->update(SimulationTimeStep);
        if(performEnergyOptimizations)
            simulation->performOptimizationSteps();
    }

    return 0;
}