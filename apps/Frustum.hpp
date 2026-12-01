#ifndef MOLESIM_FRUSTUM_HPP
#define MOLESIM_FRUSTUM_HPP

#include "Ray3D.hpp"
#include "Matrix4x4.hpp"

namespace Molesim
{
/**
 * I am a frustum.
 */
class Frustum
{
public:

    void makeFrustum(Scalar left, Scalar right, Scalar bottom, Scalar top, Scalar near, Scalar far)
    {
        leftBottomNear  = Vector3(left, bottom, -near);
        rightBottomNear = Vector3(right, bottom, -near);
        leftTopNear     = Vector3(left, top, -near);
        rightTopNear    = Vector3(right, top, -near);

        Scalar factor  = far / near;
        leftBottomFar  = leftBottomNear*factor;
        rightBottomFar = rightBottomNear*factor;
        leftTopFar = leftTopNear*factor;
        rightTopFar = rightTopNear*factor;
    }

    void makePerspective(Scalar fovy, Scalar aspect, Scalar near, Scalar far)
    {
        Scalar fovyRad = fovy*M_PI/180.0f*0.5f;
        Scalar top = near * tan(fovyRad);
        Scalar right = top * aspect;
        makeFrustum(-right, right, -top, top, near, far);
    }

    Frustum transformedWithMatrix(const Matrix4x4 &matrix) const {
        Frustum result;
        result.leftBottomNear  = matrix.transformPosition(leftBottomNear);
        result.rightBottomNear = matrix.transformPosition(rightBottomNear);
        result.leftTopNear     = matrix.transformPosition(leftTopNear);
        result.rightTopNear    = matrix.transformPosition(rightTopNear);
        result.leftBottomFar   = matrix.transformPosition(leftBottomFar);
        result.rightBottomFar  = matrix.transformPosition(rightBottomFar);
        result.leftTopFar      = matrix.transformPosition(leftTopFar);
        result.rightTopFar     = matrix.transformPosition(rightTopFar);
        return result;
    }

    Vector3 normalizedNearPlanePoint(Scalar alpha, Scalar beta) const{
        return mix(mix(leftBottomNear, rightBottomNear, alpha),
            mix(leftTopNear, rightTopNear, alpha), beta);
    }

    Vector3 normalizedFarPlanePoint(Scalar alpha, Scalar beta) const {
        return mix(mix(leftBottomFar, rightBottomFar, alpha),
            mix(leftTopFar, rightTopFar, alpha), beta);
    }

    Ray3D rayForNormalizedPoint(Scalar alpha, Scalar beta) const {
        Vector3 nearPoint = normalizedNearPlanePoint(alpha, beta);
        Vector3 farPoint = normalizedFarPlanePoint(alpha, beta);
        return Ray3D::FromTo(nearPoint, farPoint);
    }

    Vector3 leftBottomNear;
    Vector3 rightBottomNear;
    Vector3 leftTopNear;
    Vector3 rightTopNear;
    Vector3 leftBottomFar;
    Vector3 rightBottomFar;
    Vector3 leftTopFar;
    Vector3 rightTopFar;

    
};

} // End of namesapce Molesim

#endif //MOLESIM_FRUSTUM_HPP