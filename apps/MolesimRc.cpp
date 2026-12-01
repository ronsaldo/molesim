#include "Simulation.hpp"
#include "SDL.h"

namespace Molesim
{

class MolesimRc
{
public:
    void printHelp()
    {
        printf("MolesimRc\n");
    }

    void printVersion()
    {
        printf("MolesimRc version 0.1\n");
    }

    int main(int argc, const char **argv) 
    {
        std::vector<std::string> moleculeFileNames;
        SpatialSubdivisionAlgorithm spatialSubdivisionAlgorithm = SpatialSubdivisionAlgorithm::SAH_HLBVH;
        size_t randomAtomCount = 0;

        // Parse the command line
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
                else if(!strcmp(arg, "-naive"))
                {
                    spatialSubdivisionAlgorithm = SpatialSubdivisionAlgorithm::Naive;
                }
                else if(!strcmp(arg, "-grid"))
                {
                    spatialSubdivisionAlgorithm = SpatialSubdivisionAlgorithm::Grid;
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

        // Load the molecules
        simulation = std::make_shared<Simulation> ();
        simulation->spatialSubdivisionAlgorithm = spatialSubdivisionAlgorithm;
        initializeAtomColorConventions();
        for(auto &fileName : moleculeFileNames)
        {
            auto molecule = loadMolecule(fileName);
            if(!molecule)
                return 1;
            molecule->prepareForSimulation(spatialSubdivisionAlgorithm);
            simulation->molecules.push_back(molecule);
        }

        // Create the test datasets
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


        // Initialize SDL2 and create the window.
        SDL_SetHint(SDL_HINT_NO_SIGNAL_HANDLERS, "1");
        SDL_Init(SDL_INIT_VIDEO);

        window = SDL_CreateWindow("MolesimRc", SDL_WINDOWPOS_CENTERED, SDL_WINDOWPOS_CENTERED, screenWidth, screenHeight, SDL_WINDOW_SHOWN);
        if(!window)
        {
            fprintf(stderr, "Failed to create the SDL2 window\n");
            return 1;
        }

        renderer = SDL_CreateRenderer(window, -1, 0);
        if(!window)
        {
            fprintf(stderr, "Failed to create the SDL2 window\n");
            return 1;
        }

        renderTexture = SDL_CreateTexture(renderer, SDL_PIXELFORMAT_BGRA32, SDL_TEXTUREACCESS_STREAMING, screenWidth, screenHeight);
        if(!renderTexture)
        {
            fprintf(stderr, "Faile to create render texture.\n");
            return 1;
        }

        // Main loop
        while(!isQuitting)
        {
            processEvents();
            render();
        }

        // Shutdown
        SDL_DestroyTexture(renderTexture);
        SDL_DestroyRenderer(renderer);
        SDL_DestroyWindow(window);

        SDL_Quit();
        return 0;
    }

    void onKeyDown(SDL_KeyboardEvent *event)
    {   
        switch(event->keysym.sym)
        {
        case SDLK_ESCAPE:
            isQuitting = true;
            break;
        default:
            break;
        }
    }

    void onKeyUp(SDL_KeyboardEvent *event)
    {
        
    }

    void processEvent(SDL_Event *event)
    {
        switch(event->type)
        {
        case SDL_KEYDOWN:
            onKeyDown(&event->key);
            break;
        case SDL_KEYUP:
            onKeyUp(&event->key);
            break;
        case SDL_QUIT:
            isQuitting = true;
            break;
        }
    }

    void processEvents()
    {
        SDL_Event event;
        while (SDL_PollEvent(&event))
        {
            processEvent(&event);
        }
        
    }

    void render()
    {
        uint8_t *lockedPixels = 0;
        int lockedPixelsPitch = 0;
        SDL_LockTexture(renderTexture, nullptr, reinterpret_cast<void**> (&lockedPixels), &lockedPixelsPitch);

        uint8_t *destinationRow = lockedPixels;
        for(int y = 0; y < screenHeight; ++y) {
            uint32_t *rowPixels = reinterpret_cast<uint32_t*> (destinationRow);
            for(int x = 0; x < screenWidth; ++x) {
                uint8_t r = x & 0xff;
                uint8_t g = y & 0xff;
                uint8_t b = 0;
                uint8_t a = 0xff;

                rowPixels[x] = b | (g << 8) | (r << 16) | (a << 24);
            }
            
            destinationRow += lockedPixelsPitch;
        }

        SDL_UnlockTexture(renderTexture);

        SDL_RenderCopy(renderer, renderTexture, nullptr, nullptr);
        SDL_RenderPresent(renderer);
    }

    int screenWidth = 60*16;
    int screenHeight = 60*9;
    bool isQuitting = false;
    SDL_Window *window = nullptr;
    SDL_Renderer *renderer = nullptr;
    SDL_Texture *renderTexture = nullptr;
    SimulationPtr simulation;
};

} // End of namespace Molesim

int main(int argc, const char **argv) 
{
    Molesim::MolesimRc app;
    return app.main(argc, argv);
}
