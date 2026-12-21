#ifndef MOLEVIS_SIMULATION_HPP
#define MOLEVIS_SIMULATION_HPP

#include <stdio.h>
#include <stddef.h>
#include <string.h>
#include <string>
#include <vector>
#include <memory>
#include <random>
#include "Vector3.hpp"
#include "Quaternion.hpp"
#include "RigidTransform.hpp"
#include "AABox.hpp"
#include "Grid.hpp"
#include "KDTree.hpp"
#include "Octree.hpp"
#include "BVH.hpp"
#include "Sphere.hpp"
#include "AGPU/agpu.hpp"

namespace Molesim
{
typedef Grid<size_t> MoleculeGrid;
typedef KDTree<size_t> MoleculeKDTree;
typedef Octree<size_t> MoleculeOctree;
typedef BoundingVolumeHierachy<size_t> MoleculeBVH;
typedef std::shared_ptr<struct Molecule> MoleculePtr;
typedef std::shared_ptr<struct Simulation> SimulationPtr;

enum class SpatialSubdivisionAlgorithm
{
    Naive,
    Grid8,
    Grid16,
    Grid32,
    KDTree,
    Octree,
    BottomUp_LBVH,
    TopDown_LBVH,
    SAH_BVH,
    SAH_HLBVH,
    SVH_BVH,
};

const char *spatialSubdivisionAlgorithmToString(SpatialSubdivisionAlgorithm algorithm);

/**
 * Sybyl enum taken from UDock2
 */
enum class Sybyl
{
    CarbonSp3,                         // (C.3)
    CarbonSp2,                         // (C.2)
    CarbonAromatic,                    // (C.ar)
    Carbocation,                       // (guanadinium) (C.cat)
    NitrogenSp3,                       // (N.3)
    NitrogenSp2,                       // (N.2)
    NitrogenSp3PositivelyCharged,      // (N.4)
    NitrogenAromatic,                  // (N.ar)
    NitrogenAmide,                     // (N.am)
    NitrogenTrigonalPlanar,            // (N.pl3)
    OxygenSp3,                         // (O.3)
    OxygenSp2,                         // (O.2)
    OxygenInCarboxylatesAndPhosphates, // (O.co2)
    SulphurSp3,                        // (S.3)
    PhosphorusSp3,                     // (P.3)
    Fluorine,                          // (F)
    Hydrogen,                          // (H)
    Lithium                            // (Li)
};

std::string sybyl_toString(Sybyl type);
Sybyl sybyl_fromString( const std::string &type);
float sybyl_getRadius( Sybyl type );
float sybyl_getEpsilon( Sybyl type );

struct AtomRenderingState
{
    CompactVector3 position;
    float radius;
    Vector4 color;
};

struct AtomDescription
{
    float charge = 0;
    float mass = 0;
    float epsilon = 0;
    Sybyl sybyl;
    uint32_t atomicNumber;
};

struct ModelState
{
    Matrix4x4 modelMatrix;
    Matrix4x4 inverseModelMatrix;
};

struct ContactPoint
{
    Vector3 normal;
    Scalar penetrationDistance;
    Molecule *firstMolecule;
    Molecule *secondMolecule;
    size_t firstAtomIndex;
    size_t secondAtomIndex; 

    Vector3 firstRelativePoint;
    Vector3 secondRelativePoint;

    void computeNormalAndPenetrationDistance();
    Scalar computeInverseInertia();
    Scalar computeInverseLinearInertia();
    Scalar computeInverseAngularInertia();
    
    Matrix3x3 computeContactSpaceMatrix() const;
};

struct Molecule
{
    RigidTransform transform;
    RigidTransform bestTransform;
    Scalar bestTransformEnergy = INFINITY;

    Scalar linearDamping = 0.2f;
    Scalar angularDamping = 0.2f;

    Vector3 linearVelocity;
    Vector3 linearVelocityIntegrationDelta;
    Vector3 angularVelocity;
    Vector3 angularVelocityIntegrationDelta;

    Vector3 netForce;
    Vector3 netTorque;
    float totalMass = 0.0f;
    float inverseTotalMass = 0.0;
    Scalar angularMovementLimit = 0.2f;
    Scalar restitutionCoefficient = 0.2f;
	Scalar dynamicFrictionCoefficient = 0.5f;
	Scalar staticFrictionCoefficient = 0.6f;

    Matrix3x3 inertiaTensor;
    Matrix3x3 inverseInertiaTensor;
    Matrix3x3 worldInertiaTensor;
    Matrix3x3 worldInverseInertiaTensor;

    AABox boundingBox;

    std::vector<AtomDescription> atomDescriptions;
    std::vector<AtomRenderingState> atomStates;
    std::vector<std::pair<size_t, size_t>> bonds;

    MoleculeGrid grid;
    MoleculeKDTree kdTree;
    MoleculeOctree octree;
    MoleculeBVH bvh;

    agpu_buffer_ref modelStateBuffer;
    agpu_buffer_ref moleculeRenderingStateBuffer;
    agpu_shader_resource_binding_ref moleculeResourceBinding;

    void resetNetForces();
    void integrateMovement(float deltaTime);
    void setPositionAndOrientation(const Vector3 &newPosition, const Quaternion &newOrientation);
    void translateBy(const Vector3 &translation);
    void translateByAndRotateBy(const Vector3 &translation, const Vector3 &angularIncrement);

    void applyMovementAtRelativePoint(Scalar movement, const Vector3 &relativePoint, const Vector3 &normalDirection);
    void applyImpulse(const Vector3 &impulse);
    void applyImpulseInRelativePosition(const Vector3 &impulse, const Vector3 &relativePoint);

    void translateToCenterOfMass();
    void computeBoundingBox();
    void computeInertiaTensor();
    void updateWorldInertiaTensor();
    void computeBottomUp_LBVH();
    void computeTopDown_LBVH();
    void computeSAH_BVH();
    void computeSAH_HLBVH();
    void computeSVH_BVH();
    void computeKDTree();
    void computeOctree();
    void computeGrid(int gridSize);
    void prepareForSimulation(SpatialSubdivisionAlgorithm spatialSubdivisionAlgorithm);

    Scalar computeAngularInertiaForRelativeContactPoint(const Vector3 &relativePoint, const Vector3 &normal) const;
    Matrix3x3 computeVelocityPerImpulseWorldMatrixForRelativeContactPoint(const Vector3 &relativePoint) const;
    Vector3 computeVelocityAtRelativePoint(const Vector3 &relativePoint);

    void createFirstTestMolecule(SpatialSubdivisionAlgorithm spatialSubdivisionAlgorithm);
    void createSecondTestMolecule(SpatialSubdivisionAlgorithm spatialSubdivisionAlgorithm);

    void rayCastNaiveInto(const Ray3D &ray, RayCastingBestResult &result);
    void rayCastGridInto(const Ray3D &ray, RayCastingBestResult &result);
    void rayCastBVHInto(const Ray3D &ray, RayCastingBestResult &result);
    void rayCastKDTreeInto(const Ray3D &ray, RayCastingBestResult &result);
    void rayCastOctreeInto(const Ray3D &ray, RayCastingBestResult &result);
};

struct Simulation
{
    Simulation();

    void clear();
    void createMoleculesWithRandomAtoms(size_t totalCount);
    void createMoleculeWithRandomAtoms(size_t atomCount, size_t moleculeIndex);

    RayCastingBestResult rayCast(const Ray3D &ray);
    RayCastingBestResult rayCastNaive(const Ray3D &ray);
    RayCastingBestResult rayCastGrid(const Ray3D &ray);
    RayCastingBestResult rayCastBVH(const Ray3D &ray);
    RayCastingBestResult rayCastKDTree(const Ray3D &ray);
    RayCastingBestResult rayCastOctree(const Ray3D &ray);

    void resetNetForces();
    void evaluateForceGenerators(float deltaTime);
    void integrateMovement(float deltaTime);
    void detectAndResolveCollisions();
    std::vector<std::pair<MoleculePtr, MoleculePtr>> computeBroadphase();

    void computeNarrowPhase(const std::vector<std::pair<MoleculePtr, MoleculePtr>> &broadphasePairs);
    void computePairNarrowPhase(const MoleculePtr &firstMolecule, const MoleculePtr &secondMolecule);
    void computeNaivePairNarrowPhase(const MoleculePtr &firstMolecule, const MoleculePtr &secondMolecule);
    void computeGridPairNarrowPhase(const MoleculePtr &firstMolecule, const MoleculePtr &secondMolecule);
    void computeKDTreePairNarrowPhase(const MoleculePtr &firstMolecule, const MoleculePtr &secondMolecule);
    void computeOctreePairNarrowPhase(const MoleculePtr &firstMolecule, const MoleculePtr &secondMolecule);
    void computeBVHPairNarrowPhase(const MoleculePtr &firstMolecule, const MoleculePtr &secondMolecule);

    void emitContactPoint(const MoleculePtr &firstMolecule, const MoleculePtr &secondMolecule, size_t firstAtomIndex, size_t secondAtomIndex);

    Scalar computeTotalEnergy();
    Scalar computeTotalEnergyWithPairs(const std::vector<std::pair<MoleculePtr, MoleculePtr>> &broadphasePairs);
    Scalar computePairEnergy(const MoleculePtr &firstMolecule, const MoleculePtr &secondMolecule);
    Scalar computeNaivePairEnergy(const MoleculePtr &firstMolecule, const MoleculePtr &secondMolecule);
    Scalar computeGridPairEnergy(const MoleculePtr &firstMolecule, const MoleculePtr &secondMolecule);
    Scalar computeKDTreePairEnergy(const MoleculePtr &firstMolecule, const MoleculePtr &secondMolecule);
    Scalar computeOctreePairEnergy(const MoleculePtr &firstMolecule, const MoleculePtr &secondMolecule);
    Scalar computeBVHPairEnergy(const MoleculePtr &firstMolecule, const MoleculePtr &secondMolecule);

    void resolveContactManifoldsCollisionsAndConstraints();
    void resolveContactCollisionResponse(ContactPoint &contact);
    void resolveContactConstraint(ContactPoint &contact, Scalar relaxationFactor);

    void update(float deltaTime);
    void performOptimizationSteps();
    void performOptimizationLoadTransform();
    void performOptimizationStep();

    void setRandomSeed(size_t seed)
    {
        randomEngine.seed(seed);
    }

    inline int nextRandomInteger(int min, int max)
    {
        // in the range [min, max]
        std::uniform_int_distribution<> distribution(min, max);
        return distribution(randomEngine);
    }

    inline float nextRandomScalar(Scalar min, Scalar max)
    {
        // in the range [min, max)
        std::uniform_real_distribution<Scalar> distribution(min, max);
        return distribution(randomEngine);
    }

    inline Vector3 nextRandomVector(Scalar min, Scalar max)
    {
        return Vector3(nextRandomScalar(min, max), nextRandomScalar(min, max), nextRandomScalar(min, max));
    }

    std::vector<MoleculePtr> molecules;
    std::vector<ContactPoint> contactPoints;

    Scalar restingContactVelocityLimit = 0.1f;
    SpatialSubdivisionAlgorithm spatialSubdivisionAlgorithm = SpatialSubdivisionAlgorithm::SAH_HLBVH;
    size_t simulationMoleculeIndex = 0;
    size_t optimizationStepCount = 1;

    Scalar energyMaxRadiusDefault      = 12.f;
    Scalar optimizationStepSizeDefault = 1.f;

    std::mt19937 randomEngine;
};

void initializeAtomColorConventions();
MoleculePtr loadMolecule(const std::string &filename);

} // End of namespace Molesim

#endif //MOLEVIS_SIMULATION_HPP