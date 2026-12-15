#include "Simulation.hpp"
#include "Frustum.hpp"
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
        //SpatialSubdivisionAlgorithm spatialSubdivisionAlgorithm = SpatialSubdivisionAlgorithm::Naive;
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

            if(isSimulating)
            {
                const auto SimulationTimeStep = 1.0f / 60.0f;
                simulation->update(SimulationTimeStep);
            }

            if(isOptimizing)
                simulation->performOptimizationSteps();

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
        case SDLK_o:
            isOptimizing = !isOptimizing;
            break;
        case SDLK_SPACE:
            isSimulating = !isSimulating;
            break;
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

    void onMouseMotionEvent(const SDL_MouseMotionEvent &event)
    {
        if(event.state & SDL_BUTTON_LMASK)
        {
            cameraAngle += Vector3(float(event.yrel), float(event.xrel), 0) * float(0.1f/M_PI);
            cameraAngle.x = std::min(std::max(cameraAngle.x, float(-M_PI*0.5)), float(M_PI*0.5));
        }
        else if(event.state & SDL_BUTTON_RMASK)
        {
            cameraTranslation += cameraMatrix.transposed() * Vector3(float(event.xrel), float(-event.yrel), 0) * 0.1f;
        }
    }

    void onMouseWheelEvent(const SDL_MouseWheelEvent &event)
    {
        cameraTranslation += cameraMatrix.transposed() * Vector3(0, 0, -event.y);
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
        case SDL_MOUSEMOTION:
            onMouseMotionEvent(event->motion);
            break;
        case SDL_MOUSEWHEEL:
            onMouseWheelEvent(event->wheel);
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

    void renderSetupCamera()
    {
        // Update and upload the camera state
        cameraMatrix = Matrix3x3::XRotation(cameraAngle.x) * Matrix3x3::YRotation(cameraAngle.y);
        auto cameraInverseTranslation = cameraMatrix * -cameraTranslation;

        cameraInverseMatrix4x4 = Matrix4x4::WithMatrix3x3AndTranslation(cameraMatrix, cameraInverseTranslation);
        cameraMatrix4x4 = cameraInverseMatrix4x4.inverse();

        float cameraFovY = 60.0;
        float cameraAspect = float(screenWidth)/float(screenHeight);
        viewFrustum.makePerspective(cameraFovY, cameraAspect, cameraNearDistance, cameraFarDistance);

        worldFrustum = viewFrustum.transformedWithMatrix(cameraMatrix4x4);
    }

    RayCastingBestResult rayCast(const Ray3D &ray)
    {
        return simulation->rayCast(ray);
    }

    void render()
    {
        renderSetupCamera();
        uint8_t *lockedPixels = 0;
        int lockedPixelsPitch = 0;
        SDL_LockTexture(renderTexture, nullptr, reinterpret_cast<void**> (&lockedPixels), &lockedPixelsPitch);

        float inverseScreenWidth = 1.0f / screenWidth;
        float inverseScreenHeight = 1.0f / screenHeight;
        uint8_t *destinationRow = lockedPixels;
        for(int y = 0; y < screenHeight; ++y) {
            float beta = 1.0f - float(y) * inverseScreenHeight;
            uint32_t *rowPixels = reinterpret_cast<uint32_t*> (destinationRow);

            for(int x = 0; x < screenWidth; ++x) {
                float alpha = float(x) * inverseScreenWidth;

                Ray3D ray = worldFrustum.rayForNormalizedPoint(alpha, beta);
                auto rayResult = rayCast(ray);
                if(rayResult.hasResult)
                {
                    float NdotV = max(0.0, -ray.direction.dot(rayResult.bestResultNormal));
                    Vector4 color = (rayResult.bestResultColor*NdotV).colorSqrt();
                    uint8_t r = color.x*255;
                    uint8_t g = color.y*255;
                    uint8_t b = color.z*255;
                    uint8_t a = 0xff;
                    rowPixels[x] = b | (g << 8) | (r << 16) | (a << 24);
                }
                else
                {
                    rowPixels[x] = 0xff404040;
                }
            }
            
            destinationRow += lockedPixelsPitch;
        }

        SDL_UnlockTexture(renderTexture);

        SDL_RenderCopy(renderer, renderTexture, nullptr, nullptr);
        SDL_RenderPresent(renderer);
    }

    int screenWidth = 30*16;
    int screenHeight = 30*9;
    bool isQuitting = false;
    bool isSimulating = false;
    bool isOptimizing = false;
    SDL_Window *window = nullptr;
    SDL_Renderer *renderer = nullptr;
    SDL_Texture *renderTexture = nullptr;

    Matrix3x3 cameraMatrix = Matrix3x3::Identity();
    Matrix4x4 cameraInverseMatrix4x4;
    Matrix4x4 cameraMatrix4x4;
    Vector3 cameraAngle = Vector3{0, 0, 0};
    Vector3 cameraTranslation = Vector3{0, 0.5, 2};

    Scalar cameraNearDistance = 0.1f;
    Scalar cameraFarDistance = 1000.0f;
    Frustum viewFrustum;
    Frustum worldFrustum;

    SimulationPtr simulation;
};

} // End of namespace Molesim

int main(int argc, const char **argv) 
{
    Molesim::MolesimRc app;
    return app.main(argc, argv);
}
