#ifndef SimTK_SIMBODY_CABLE_SPAN_H_
#define SimTK_SIMBODY_CABLE_SPAN_H_

/*-----------------------------------------------------------------------------
                               Simbody(tm)
-------------------------------------------------------------------------------
 Copyright (c) 2024 Authors.
 Authors: Pepijn van den Bos
 Contributors: Nicholas Bianco

 Licensed under the Apache License, Version 2.0 (the "License"); you may
 not use this file except in compliance with the License. You may obtain a
 copy of the License at http://www.apache.org/licenses/LICENSE-2.0.

 Unless required by applicable law or agreed to in writing, software
 distributed under the License is distributed on an "AS IS" BASIS,
 WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 See the License for the specific language governing permissions and
 limitations under the License.
 ----------------------------------------------------------------------------*/

#include "simbody/internal/MobilizedBody.h"
#include "simbody/internal/common.h"

namespace SimTK
{

/** @class SimTK::CableSpanObstacleIndex
This is a unique integer type for identifying obstacles within a particular
CableSpan. These begin at zero for each CableSpan. **/
SimTK_DEFINE_UNIQUE_INDEX_TYPE(CableSpanObstacleIndex);

/** @class SimTK::CableSpanViaPointIndex
This is a unique integer type for identifying via points within a particular
CableSpan. These begin at zero for each CableSpan. **/
SimTK_DEFINE_UNIQUE_INDEX_TYPE(CableSpanViaPointIndex);

/** @class SimTK::CableSpanIndex
This is a unique integer type for quickly identifying specific cables for fast
lookup purposes. These begin at zero for each CableSubsystem. **/
SimTK_DEFINE_UNIQUE_INDEX_TYPE(CableSpanIndex);

/** @enum CableSpanAlgorithm
These are the different solver options for computing the optimal path of a
CableSpan. These options change the cost function and the computed descending
direction for reaching the optimal path.

In all algorithms, reversed geodesic tangents (dot(e,t) < 0) are reinitialized
with zero length, or lifted off the surface if the adjacent straight line
segments double back on each other.

see CableSpan::setAlgorithm **/
enum class CableSpanAlgorithm
{
    /** This is the original algorithm as described in:

    Scholz, A., Sherman, M., Stavness, I. et al (2015). A fast multi-obstacle
    muscle wrapping method using natural geodesic variations. Multibody System
    Dynamics 36, 195–219, DOI https://doi.org/10.1007/s11044-015-9451-1.

    The path error vector captures the misalignment of the straight line and
    curved segments at the contact points. The computation of the path is then
    done by driving this path error to zero (up to tolerance), such that all
    segments are smoothly connected, and the optimization step size converges
    to zero.

    A drawback of this algorithm is that it converges to any cable length
    optimum. This means that the cable might be of maximum length or minimal
    length. **/
    Scholz2015,
    /** The Minimal length algorithm finds the optimal path by minimizing the
    total cable length directly, while enforcing the contour constraints.

    The first step is to describe the total cable length using a second order
    approximation:
    <pre>
    l(q) = l + ~g * q + ~q * H * q / 2 + ...
    </pre>
    where l is the total cable length, q is the vector of natural geodesic
    corrections (see Scholz2015 paper), g and H are the gradient and Hessian of
    l to q.

    For the constraints we use the normal path errors described in the
    Scholz2015 paper:
    <pre>
    c_i(q) = [ ~e_P * n_P ]
             [ ~e_Q * n_Q ]
    </pre>
    where c is the vector of constraints, c_i are the two constraint elements
    associated with the i-th curve segment, e_P is the direction of the
    straight line segment at the P frame, n_P is normal direction at the
    P-frame, and similarly for e_Q and n_Q.
    Taking the first order approximation of these constraints gives:
    <pre>
    c(q) = c + J * q + ...
    </pre>

    The optimization problem that is solved is then posed as:

    minimize l(q) subject to c(q) = 0

    This problem is solved by repeatedly solving a Quadratic Program given by:
    <pre>
    [ Q   J^T ]   [ q ]   [ -g ]
    [ J   0   ] * [ λ ] = [ -c ]
    </pre>
    where Q is a symmetric positive definite approximation of H, and λ are the
    lagrange multipliers.

    The approximation Q is used because H is itself not symmetric positive
    definite. Q is obtained from H by flipping the sign of any negative
    eigenvalues of H, to get a positive definite approximation. Consider the
    following eigen decomposition:
    <pre>
    (H + ~H)/2 = ~P D P
    </pre>
    Then Q is given as:
    <pre>
    Q = ~P abs(D) P
    </pre>

    For a comparison between Algorithm::Scholz2015 and this
    Algorithm::MinimumLength see https://github.com/simbody/simbody/pull/814. **/
    MinimumLength,
    /** A least-squares algorithm that directly aligns the straight segments
    with the oriented geodesic tangents. At each contact point it minimizes the
    squared direction mismatch:
    <pre>
    f = sum ||e - t||^2 / 2
      = sum ((dot(e,t) - 1)^2 + dot(e,n)^2 + dot(e,b)^2) / 2.
    </pre>
    Here e is the straight segment's unit direction and (t,n,b) is the
    geodesic's Frenet frame, oriented from cable origin to termination.
    This cost directly penalizes antiparallel tangents which can occur when
    minimizing normal and binormal errors alone. Because e and t are unit
    vectors, f = sum (1 - dot(e,t)), which vanishes for any tangent-continuous
    path. Such a path is a stationary point of the cable length but not
    necessarily a minimum, so this algorithm does not guarantee a minimum
    length solution. For example, it can converge to a geodesic arc longer
    than pi on a sphere or remain on a long wrap. It also does not drive
    lift-off: the solver follows the smooth wrapping solution and may fail to
    converge when that solution ceases to exist (e.g., as a geodesic's length
    goes to zero).

    A regularized Gauss-Newton step uses the analytic derivatives of the three
    residual components in the moving Frenet frame. Column-scaled damping,
    including the curve-length correction, decreases with the alignment error
    at each obstacle's contact points down to a small floor. Convergence is
    measured using the maximum misalignment angle in radians. **/
    AlignmentCost,
};

class MultibodySystem;
class CableSubsystem;
class CableSubsystemTestHelper;

//==============================================================================
/** This class describes a point on a mobilized body that a CableSpan is
attached to (the origin or termination) or passes through (a via point).

A station is either fixed in the body frame, or it is a "moving" station whose
location in the body frame is a function of a set of generalized coordinates,
station_B = f(q). The k-th argument of the function is the generalized
coordinate coordinateIndexes[k] of the mobilized body coordinateBodies[k]. The
function must support first derivatives, which are used for the cable
lengthening speed and for the generalized forces applied by
CableSpan::applyMobilityForces(). **/
class SimTK_SIMBODY_EXPORT CableSpanStation final {
public:
    /** Create a station that is fixed in the body frame.
    @param station_B The station in body fixed coordinates. **/
    CableSpanStation(const Vec3& station_B);

    /** Create a moving station whose location in the body frame is a function
    of a set of generalized coordinates.
    @param station_B The station in the body frame as a function of the
    coordinates.
    @param coordinateBodies The mobilized body of each function argument.
    @param coordinateIndexes The coordinate index of each function argument.
    @throws Exception::ErrorCheck if station_B is null, if coordinateBodies
    and coordinateIndexes differ in size, if the number of function arguments
    does not match the number of coordinates, or if the function does not
    support first derivatives. **/
    CableSpanStation(
        std::shared_ptr<const Function_<Vec3>> station_B,
        const Array_<MobilizedBodyIndex>& coordinateBodies,
        const Array_<MobilizerQIndex>& coordinateIndexes);

    /** Whether this station is a function of generalized coordinates. **/
    bool isMoving() const;

    /** Get the station in body fixed coordinates.
    @throws Exception::ErrorCheck if the station is moving. **/
    const Vec3& getFixedStation() const;

    /** Get the function defining the station in the body frame.
    @throws Exception::ErrorCheck if the station is fixed. **/
    const Function_<Vec3>& getFunction() const;

    /** Get the number of generalized coordinates the station depends on.
    Returns zero if the station is fixed. **/
    int getNumCoordinates() const;

    /** Get the mobilized body of each coordinate argument of the function.
    Returns an empty array if the station is fixed. **/
    const Array_<MobilizedBodyIndex>& getCoordinateBodies() const;

    /** Get the mobilizer q index of each coordinate argument of the function.
    Returns an empty array if the station is fixed. **/
    const Array_<MobilizerQIndex>& getCoordinateIndexes() const;

private:
    // The station in the body frame (fixed station only).
    Vec3 m_station_B{NaN};
    // The station as a function of generalized coordinates (moving station
    // only).
    std::shared_ptr<const Function_<Vec3>> m_function;
    Array_<MobilizedBodyIndex> m_coordinateBodies;
    Array_<MobilizerQIndex> m_coordinateIndexes;
};

//==============================================================================
/** This class represents the path of a frictionless cable from an origin point
on a body, over geometric obstacles and through via points on other bodies, to a
final termination point.

The CableSpan's path can be seen as consisting of straight line segments and
curved line segments: A curved segment over each obstacle, and straight segments
connecting them to each other and to via points and the end points. Each curved
segment is computed as a geodesic to give (in some sense) a shortest path over
the surface. During a simulation the cable can slide freely over the obstacle
surfaces. It can lose contact with a surface and miss that obstacle in a
straight line. Similarly the cable can touchdown on the obstacle if the surface
obstructs the straight line segment again. The cable will always slide freely
through any via points present in the path.

The path is computed as an optimization problem by computing natural geodesic
corrections for each curve segment to compute the locally shortest path,
as described in the following publication:

    Scholz, A., Sherman, M., Stavness, I. et al (2015). A fast multi-obstacle
    muscle wrapping method using natural geodesic variations. Multibody System
    Dynamics 36, 195–219.

The overall path is locally the shortest, allowing winding over an obstacle
multiple times, without flipping to the other side. The wrapping solver can
optionally use the solution from the previous time step as a warm start to
improve performance during forward dynamics simulations (see method
`getUseWarmStart()` for more information).

During initialization the path is assumed to be in contact with each obstacle at
the user defined contact-point-hint. At each contact point a
zero-length-geodesic is computed with the tangent estimated as pointing from the
previous path point to the next path point. From this configuration, the solver
is started, and the geodesics will be corrected until the entire path is smooth.

Important to note is that the cable's interaction with the obstacles is ordered
based on the order in which they were added. That is, if three obstacles are
added to a cable, then, the cable can wrap over the first, then the second, and
then the third. If the first obstacle spatially collides with the path twice it
will not actually wrap over it twice. Use CablePath if this is not the desired
behavior.

When via points are present in the cable, the cable is internally divided into
cable segments separated by the via points. Obstacles separated by via points
have no interaction when geodesic corrections are applied during optimization,
and therefore the path for each cable segment is solved independently. This
approach is advantageous since cable segments with different sets of wrap
obstacles may require a different number of optimization iterations to converge.

The origin, termination, and via points are each specified as a CableSpanStation
on a mobilized body. A station may be a point fixed in the body frame, or it may
move relative to its body as a function of generalized coordinates (see
CableSpanStation). Moving stations do work through the coordinates they depend
on, so applyBodyForces() alone does not capture all of the cable's forces.
Force elements should use applyForces(), or applyBodyForces() together with
applyMobilityForces().

Note that a CableSpan is a geometric object, not a force or constraint element.
That is, a CableSpan alone will not influence the behavior of a simulation.
However, forces and constraint elements can be constructed that make use of a
CableSpan to generate forces.

A CableSpan must be registered with a CableSubsystem which manages their
runtime evaluation. **/
class SimTK_SIMBODY_EXPORT CableSpan final {
public:
    /** Construct a new cable that can be configured later. **/
    CableSpan();
    /** Delete the cable if this handle was the last reference to it. **/
    ~CableSpan() noexcept = default;
    /** Copy constructor is shallow and reference counted. **/
    CableSpan(const CableSpan&) = default;
    /** Copy assignment is shallow and reference counted. **/
    CableSpan& operator=(const CableSpan& source) = default;
    CableSpan(CableSpan&&) noexcept               = default;
    CableSpan& operator=(CableSpan&&) noexcept    = default;

    /** @name Cable construction */
    ///@{

    /** Create a straight-line cable spanning between a point fixed on one body
    to one fixed on another body. You can add obstacles and move the end points
    later.
    @param subsystem The subsystem that this cable is adopted by.
    @param originBody The mobilized body that the origin point is attached to.
    @param originStation The origin point of the cable on the origin body.
    @param terminationBody The mobilized body that the termination point is
    attached to.
    @param terminationStation The termination point of the cable on the
    termination body. **/
    CableSpan(
        CableSubsystem& subsystem,
        MobilizedBodyIndex originBody,
        const CableSpanStation& originStation,
        MobilizedBodyIndex terminationBody,
        const CableSpanStation& terminationStation);

    /** Add an obstacle to the cable's path that must be wrapped over.
    @param obstacleBody The body that the contact geometry is rigidly attached
    to.
    @param X_BS Transform specifying the location and orientation of the
    contact geometry's origin frame with respect to the mobilized body.
    @param obstacleGeometry The geometry of the obstacle's surface.
    @return The index of the added obstacle in this cable. **/
    CableSpanObstacleIndex addObstacle(
        MobilizedBodyIndex obstacleBody,
        const Transform& X_BS,
        std::shared_ptr<const ContactGeometry> obstacleGeometry);

    /** Add an obstacle to the cable's path that must be wrapped over.
    @param obstacleBody The body that the contact geometry is rigidly attached
    to.
    @param X_BS Transform specifying the location and orientation of the
    contact geometry's origin frame with respect to the mobilized body.
    @param obstacleGeometry The geometry of the obstacle's surface.
    @param contactPointHint_S A guess for the cable's initial contact point on
    the obstacle, in local surface frame coordinates. The point will be used as
    a starting point when computing the initial cable path. As such, it does
    not have to lie on the contact geometry's surface, nor does it have to
    belong to a valid cable path. If a smooth path cannot be made through the
    hint, the contact point is placed instead where the straight line between
    the neighboring path points comes closest to the surface.
    @return The index of the added obstacle in this cable. **/
    CableSpanObstacleIndex addObstacle(
        MobilizedBodyIndex obstacleBody,
        const Transform& X_BS,
        std::shared_ptr<const ContactGeometry> obstacleGeometry,
        const Vec3& contactPointHint_S);

    /** Get the number of obstacles added to the path. **/
    int getNumObstacles() const;

    /** Add a via point that the cable's path must pass through.
    @param viaPointBody The body that the via point is attached to.
    @param station The via point's station on the body.
    @return The index of the added via point in this cable. **/
    CableSpanViaPointIndex addViaPoint(
        MobilizedBodyIndex viaPointBody,
        const CableSpanStation& station);

    /** Get the number of via points added to the path. **/
    int getNumViaPoints() const;

    /** Whether any of the cable's stations (origin, termination, or via
    points) is a moving station.
    @see CableSpanStation **/
    bool hasMovingStations() const;

    /** Get the mobilized bodies whose generalized coordinates the cable's
    moving stations depend on, without duplicates. **/
    Array_<MobilizedBodyIndex> getMovingStationBodies() const;

    /** Get the cable's index in the CableSubsystem. **/
    CableSpanIndex getIndex() const;

    ///@}

    /** @name End points configuration */
    ///@{

    /** Get the index of the mobilized body that the cable's origin point is
    attached to. **/
    MobilizedBodyIndex getOriginBodyIndex() const;

    /** Set the index of the mobilized body that the cable's origin point is
    attached to. **/
    void setOriginBodyIndex(MobilizedBodyIndex originBody);

    /** Get the index of the mobilized body that the cable's termination point
    is attached to. **/
    MobilizedBodyIndex getTerminationBodyIndex() const;

    /** Set the index of the mobilized body that the cable's termination point
    is attached to. **/
    void setTerminationBodyIndex(MobilizedBodyIndex terminationBody);

    /** Get the cable's origin point defined in body fixed coordinates.
    @throws Exception::ErrorCheck if the origin is a moving station; use
    calcOriginStation() instead. **/
    Vec3 getOriginStation() const;

    /** Calculate the cable's origin point in body fixed coordinates. Unlike
    getOriginStation(), this supports moving stations, for which the State
    must be realized to Stage::Position.
    @param state State of the system. **/
    Vec3 calcOriginStation(const State& state) const;

    /** Set the cable's origin point on the origin body. **/
    void setOriginStation(const CableSpanStation& originStation);

    /** Get the cable's termination point defined in body fixed coordinates.
    @throws Exception::ErrorCheck if the termination is a moving station; use
    calcTerminationStation() instead. **/
    Vec3 getTerminationStation() const;

    /** Calculate the cable's termination point in body fixed coordinates.
    Unlike getTerminationStation(), this supports moving stations, for which the
    State must be realized to Stage::Position.
    @param state State of the system. **/
    Vec3 calcTerminationStation(const State& state) const;

    /** Set the cable's termination point on the termination body. **/
    void setTerminationStation(const CableSpanStation& terminationStation);

    ///@}

    /** @name End point computations */
    ///@{

    /** Calculate the cable span tangent direction at the origin. The direction
    points along the path from the origin towards the termination.
    State must be realized to Stage::Position.
    @param state State of the system.
    **/
    UnitVec3 calcOriginTangentDirection(const State& state) const;

    /** Calculate the unit force exerted by the cable at the cable origin (in
    ground frame). The force is applied tangent to the cable span pointing
    towards the termination, i.e., the same direction as returned by
    calcOriginTangentDirection(). The effect of a tensile force applied to the
    cable can be obtained by multiplying the returned unit force by the cable
    tension. State must be realized to Stage::Position.
    @param state State of the system.
    @param[out] unitForce_G The resulting unit spatial force in ground frame.
    **/
    void calcOriginUnitForce(
        const State& state,
        SpatialVec& unitForce_G) const;

    /** Calculate the cable span tangent direction at the termination. The
    direction points along the path from the origin towards the termination.
    State must be realized to Stage::Position.
    @param state State of the system.
    **/
    UnitVec3 calcTerminationTangentDirection(const State& state) const;

    /** Calculate the unit force exerted by the cable at the cable termination
    (in ground frame). The force is applied tangent to the cable span pointing
    towards the origin, i.e., the opposite of the direction returned by
    calcTerminationTangentDirection(). The effect of a tensile force applied to
    the cable can be obtained by multiplying the returned unit force by the
    cable tension. State must be realized to Stage::Position.
    @param state State of the system.
    @param[out] unitForce_G The resulting unit spatial force in ground frame.
    **/
    void calcTerminationUnitForce(
        const State& state,
        SpatialVec& unitForce_G) const;

    ///@}

    /** @name Obstacle configuration */
    ///@{

    /** Get the index of the mobilized body that the obstacle is attached to.
    @param ix The index of the obstacle in this CableSpan.
    @return The index of the mobilized body that the obstacle is attached
    to. **/
    const MobilizedBodyIndex& getObstacleMobilizedBodyIndex(
        CableSpanObstacleIndex ix) const;

    /** Set the index of the mobilized body that the obstacle is attached to.
    @param ix The index of the obstacle in this CableSpan.
    @param body The index of the mobilized body that the obstacle is attached
    to. **/
    void setObstacleMobilizedBodyIndex(
        CableSpanObstacleIndex ix,
        MobilizedBodyIndex body);

    /** Get the orientation and position of the obstacle's surface with respect
    to its mobilized body.
    @param ix The index of the obstacle in this CableSpan.
    @return The orientation and position of the obstacle's surface with respect
    to it's mobilized body. **/
    const Transform& getObstacleTransformSurfaceToBody(
        CableSpanObstacleIndex ix) const;

    /** Set the orientation and position of the obstacle's surface with respect
    to its mobilized body.
    @param ix The index of the obstacle in this CableSpan.
    @param X_BS The orientation and position of the obstacle's surface with
    respect to it's mobilized body. **/
    void setObstacleTransformSurfaceToBody(
        CableSpanObstacleIndex ix,
        const Transform& X_BS);

    /** Get the obstacle's ContactGeometry.
    @param ix The index of the obstacle in this CableSpan.
    @return The obstacle's surface geometry. **/
    const ContactGeometry& getObstacleContactGeometry(
        CableSpanObstacleIndex ix) const;

    /** Set the obstacle's ContactGeometry.
    @param ix The index of the obstacle in this CableSpan.
    @param obstacleGeometry The obstacle's surface geometry. **/
    void setObstacleContactGeometry(
        CableSpanObstacleIndex ix,
        std::shared_ptr<const ContactGeometry> obstacleGeometry);

    /** Get the point on the obstacle used to compute the initial path.
    @param ix The index of the obstacle in this CableSpan.
    @return The point in the obstacle's local surface coordinates. **/
    Vec3 getObstacleContactPointHint(CableSpanObstacleIndex ix) const;

    /** Set the point on the obstacle used to compute the initial path.
    @param ix The index of the obstacle in this CableSpan.
    @param contactPointHint_S A guess for the cable's initial contact point on
    the obstacle, in local surface frame coordinates. The point will be used as
    a starting point when computing the initial cable path. As such, it does
    not have to lie on the contact geometry's surface, nor does it have to
    belong to the optimal cable path. If a smooth path cannot be made through
    the hint, the contact point is placed instead where the straight line
    between the neighboring path points comes closest to the surface. **/
    void setObstacleContactPointHint(
        CableSpanObstacleIndex ix,
        Vec3 contactPointHint_S);

    ///@}

    /** @name Via point configuration */
    ///@{

    /** Get the index of the mobilized body that the via point is attached to.
    @param ix The index of the via point in this CableSpan.
    @return The index of the mobilized body that the via point is attached to.
    **/
    const MobilizedBodyIndex& getViaPointMobilizedBodyIndex(
        CableSpanViaPointIndex ix) const;

    /** Set the index of the mobilized body that the via point is attached to.
    @param ix The index of the via point in this CableSpan.
    @param body The index of the mobilized body that the via point is attached
    to. **/
    void setViaPointMobilizedBodyIndex(
        CableSpanViaPointIndex ix,
        MobilizedBodyIndex body);

    /** Get the station of the via point in body fixed coordinates.
    @param ix The index of the via point in this CableSpan.
    @return The station of the via point in body fixed coordinates.
    @throws Exception::ErrorCheck if the via point is a moving station; use
    calcViaPointStation() instead. **/
    Vec3 getViaPointStation(CableSpanViaPointIndex ix) const;

    /** Calculate the station of the via point in body fixed coordinates.
    Unlike getViaPointStation(), this supports moving stations, for which the
    State must be realized to Stage::Position.
    @param state State of the system.
    @param ix The index of the via point in this CableSpan.
    @return The station of the via point in body fixed coordinates. **/
    Vec3 calcViaPointStation(
        const State& state,
        CableSpanViaPointIndex ix) const;

    /** Set the station of the via point.
    @param ix The index of the via point in this CableSpan.
    @param station The station of the via point on its body. **/
    void setViaPointStation(
        CableSpanViaPointIndex ix,
        const CableSpanStation& station);

    ///@}

    /** @name Solver configuration */
    ///@{

    /** Get the accuracy used by the numerical integrator when computing a
    geodesic over an obstacle.
    Note: This does not affect the integrator that is used to propagate the
    multibody system over time, that is a different integrator. **/
    Real getCurveSegmentAccuracy() const;

    /** Set the accuracy used by the numerical integrator when computing a
    geodesic over an obstacle.
    Note: This does not affect the integrator that is used to propagate the
    multibody system over time, that is a different integrator. **/
    void setCurveSegmentAccuracy(Real accuracy);

    /** Get the maximum number of solver iterations for finding the optimal
    path. **/
    int getSolverMaxIterations() const;

    /** Set the maximum number of solver iterations for finding the optimal
    path. **/
    void setSolverMaxIterations(int maxIterations);

    /** Number of solver iterations used to compute the current cable's path.
    State must be realized to Stage::Position. If via points are present in the
    cable, the sum of the iterations used to compute the path for each cable
    segment is returned.
    @param state System State.
    @return Number of solver iterations used. **/
    int getNumSolverIterations(const State& state) const;

    /** Get the smoothness tolerance used to compute the optimal path.
    The (non) smoothness is defined as the angular discontinuity at the points
    where straight- and curved-line segments meet, measured in radians. When
    computing the optimal path this smoothness is optimized, and the solver
    stops when reaching given tolerance.

    At each contact point the angle is computed between the straight line
    direction e and the geodesic tangent t, using the geodesic's Frenet frame
    (t,n,b):
    <pre>
    angle = atan2(hypot(dot(e,n), dot(e,b)), dot(e,t))
    </pre>
    so a folded path (e = -t) has a smoothness of pi.
    **/
    Real getSmoothnessTolerance() const;

    /** Set the smoothness tolerance used to compute the optimal path.
    See CableSpan::getSmoothnessTolerance.
    **/
    void setSmoothnessTolerance(Real tolerance);

    /** The smoothness of the current cable's path.
    If via points are present in the cable, the maximum smoothness error across
    all cable segments is returned.
    See CableSpan::getSmoothnessTolerance.
    State must be realized to Stage::Position. **/
    Real getSmoothness(const State& state) const;

    /** Set the algorithm used to compute the optimal path. **/
    void setAlgorithm(CableSpanAlgorithm algorithm);

    /** Whether the solver uses the previously computed path as a warm
    start to compute the next path solution. When true (the default), each path
    computation is seeded with the previous optimal path, which is typically
    much faster. When false, the path is always recomputed from each obstacle's
    initial contact-point hint (see addObstacle and setObstacleContactPointHint)
    every time the State is realized to Stage::Position. **/
    bool getUseWarmStart() const;

    /** Set whether the solver uses the previously computed path as a warm
    start to compute the next path solution.
    @note Changing this setting invalidates the Stage::Topology cache.
    Therefore, callers should re-realize the system to Stage::Topology and
    obtain a new State before any new computations. **/
    void setUseWarmStart(bool useWarmStart);

    ///@}

    /** @name Path computations */
    ///@{

    /** Get the total cable length.
    State must be realized to Stage::Position.
    @param state State of the system.
    @return The total cable length. **/
    Real calcLength(const State& state) const;

    /** Get the derivative of the total cable length.
    State must be realized to Stage::Velocity.
    @param state State of the system.
    @return The time derivative of the total cable length. **/
    Real calcLengthDot(const State& state) const;

    /** Given a tension > 0 acting uniformly along this cable, compute the
    resulting forces applied to the bodies it touches.
    The body forces are added into the appropriate slots in the supplied Array
    which has one entry per body in the same format as is supplied to the
    calcForce() method of force elements. If the supplied tension is <= 0,
    signifying a slack cable, this method does nothing.

    @see applyMobilityForces(), applyForces() **/
    void applyBodyForces(
        const State& state,
        Real tension,
        Vector_<SpatialVec>& bodyForcesInG) const;

    /** Given a tension > 0 acting uniformly along this cable, compute the
    generalized forces produced by moving stations (see CableSpanStation), in
    addition to the body forces from applyBodyForces(). A moving station s_B(q)
    does work through the coordinates q it depends on, so the tension
    contributes the generalized forces tension * (R_GB * ds_B/dq)^T * t, where t
    is the unit force direction at the station. These are mapped to mobility
    forces and added into the supplied Vector, which has one entry per mobility
    in the same format as is supplied to the calcForce() method of force
    elements. If the supplied tension is <= 0, or the cable has no moving
    stations, this method does nothing.

    @see applyBodyForces(), applyForces() **/
    void applyMobilityForces(
        const State& state,
        Real tension,
        Vector& mobilityForces) const;

    /** Given a tension > 0 acting uniformly along this cable, compute all
    body and mobility forces it produces. If the supplied tension is <= 0,
    signifying a slack cable, this method does nothing.

    @see applyBodyForces(), applyMobilityForces() **/
    void applyForces(
        const State& state,
        Real tension,
        Vector_<SpatialVec>& bodyForcesInG,
        Vector& mobilityForces) const;

    /** Compute the cable power.
    State must be realized to Stage::Position.
    @param state State of the system.
    @param tension The tension force in the cable.
    @return The cable power. **/
    Real calcCablePower(const State& state, Real tension) const;

    /** Compute the moment arms of this cable with respect to all generalized
    coordinates q of the system, ignoring the effects of any kinematic
    constraints in the system.

    The moment arms are computed using the generalized force method of
    Sherman, Seth, and Delp (2013), "What is a moment arm? Calculating muscle
    effectiveness in biomechanical models using generalized coordinates". The
    moment arm with respect to a coordinate qᵢ is
    <pre>
    rᵢ = ~f * Cᵢ / s
    </pre>
    where s is a unit cable tension, f = ~J * F are the mobility forces, and
    Cᵢ is the coupling matrix: the generalized speeds u for which the rate of
    qᵢ is 1. With constraints ignored, Cᵢ = N⁻¹ * qdot, where qdotᵢ = 1 and
    all other qdot are zero. For mobilizers whose generalized speeds are not
    the time derivatives of their coordinates (i.e., u != qdot), the moment arms
    are mapped to q-space via r = ~N⁻¹ * f / s.

    State must be realized to Stage::Position.
    @param state State of the system.
    @param momentArms The moment arms (one entry per q), resized if needed. **/
    void calcMomentArmsIgnoringConstraints(
        const State& state,
        Vector& momentArms) const;

    /** Compute the moment arm of this cable with respect to a single
    generalized coordinate q, ignoring the effects of any kinematic
    constraints in the system. See calcMomentArmsIgnoringConstraints() for
    details.

    State must be realized to Stage::Position.
    @param state State of the system.
    @param qIndex The index of the generalized coordinate in the system.
    @return The moment arm. **/
    Real calcMomentArmIgnoringConstraints(
        const State& state,
        QIndex qIndex) const;

    /** Compute the moment arm of this cable with respect to a single
    generalized coordinate qᵢ, taking into account the coordinates that are
    coupled to qᵢ via the constraints enabled in `state`.

    The moment arm is computed using the generalized force method (see
    calcMomentArmsIgnoringConstraints()):
    <pre>
    rᵢ = ~f * Cᵢ / s
    </pre>
    where s is a unit cable tension and f are the resulting mobility forces.
    The coupling matrix is Cᵢ = u / qdotᵢ, where u are a set of generalized
    speeds such that the velocity-level constraints are satisfied.

    Coordinates that are not involved in any constraint are held fixed during
    computation of the coupling matrix. If more than one coupled motion is
    possible, the one whose qdot is closest to moving qᵢ alone is used.
    Coordinates prescribed as a function of time (e.g., by a
    Constraint::PrescribedMotion or a Motion) are held fixed, since the moment
    arm depends only on the system's geometry. To compute the moment arm with
    respect to a coordinate that is locked or prescribed by a constraint, pass
    a copy of the State with that constraint disabled. An exception is thrown if
    qᵢ cannot move without violating the constraints enabled in `state`.

    State must be realized to Stage::Velocity, since the constraints may use
    velocity-stage information. The generalized speeds in `state` do not
    affect the result if the velocity-level constraints are linear in the
    generalized speeds (e.g., Constraint::NoSlip1D). Otherwise (e.g., a
    nonlinear Constraint::SpeedCoupler), the allowed motions depend on the
    speeds, and the constraints are linearized at the speeds in `state`.

    @param state State of the system.
    @param qIndex The index of the generalized coordinate in the system.
    @return The moment arm. **/
    Real calcMomentArm(const State& state, QIndex qIndex) const;

    /** Compute the moment arms of this cable with respect to all generalized
    coordinates, taking into account the coordinates that are coupled via the
    constraints enabled in `state`. See calcMomentArm() for details. Rather
    than throwing, the moment arm is set to NaN for each coordinate that
    cannot move without violating the constraints enabled in `state`.

    The constraint-dependent part of the computation is cached in `state` and
    shared by all cables in the system until the Velocity stage is
    invalidated, so this is much cheaper than calling calcMomentArm() once per
    coordinate.

    State must be realized to Stage::Velocity.
    @param state State of the system.
    @param momentArms The moment arms (one entry per q), resized if needed. **/
    void calcMomentArms(const State& state, Vector& momentArms) const;

    /** Compute points on the path spanned by this cable suitable for
    visualization purposes.
    State must be realized to Stage::Position.
    @param state System State.
    @param sink Where the path points (in ground frame) will be written to. **/
    void calcDecorativePathPoints(
        const State& state,
        const std::function<void(Vec3 point_G)>& sink) const;

    /** Compute `numCurveSegmentSamples` equally-spaced points for each curve
    segment along the path spanned by this cable and emit them to `sink`.
    This can be useful for visualization purposes, where it can be important to
    limit the amount of visualized path points for performance reasons. When an
    obstacle is not in contact with the cable its decorative path points are
    emitted at the point on the cable closest to that obstacle. Therefore, the
    number of emitted points remains constant: the origin and termination
    points, the via points, and the number of obstacles times
    `numCurveSegmentSamples`.

    State must be realized to Stage::Position.
    @param state System State.
    @param numCurveSegmentSamples The number of samples to take per curve
                                  segment (minimum is 2).
    @param sink Where the path points (in ground frame) will be written to. **/
    void calcResampledDecorativePathPoints(
        const State& state,
        int numCurveSegmentSamples,
        const std::function<void(Vec3 point_G)>& sink) const;

    ///@}

    /** @name Curve segment computations */
    ///@{

    /** Returns true when the cable is in contact with the obstacle.
    State must be realized to Stage::Position.
    @param state State of the system.
    @param ix The index of the obstacle in this CableSpan. **/
    bool isInContactWithObstacle(const State& state, CableSpanObstacleIndex ix)
        const;

    /** Compute the Frenet frame associated with the obstacle's curve segment at
    the initial contact point on that obstacle.
    If the path is not in contact with the obstacle's surface the frame will
    contain invalid data (NaNs). The Frenet frame is measured relative to
    ground, with the tangent along the X axis, the surface normal along the Y
    axis and the binormal along the Z axis.
    State must be realized to Stage::Position.
    @param state State of the system.
    @param ix The index of the obstacle in this CableSpan.
    @return The Frenet frame at the obstacle's initial contact point. **/
    Transform calcCurveSegmentInitialFrenetFrame(
        const State& state,
        CableSpanObstacleIndex ix) const;

    /** Compute the Frenet frame associated with the obstacle's curve segment at
    the final contact point on that obstacle.
    If the path is not in contact with the obstacle's surface the frame will
    contain invalid data (NaNs). The Frenet frame is measured relative to
    ground, with the tangent along the X axis, the surface normal along the Y
    axis and the binormal along the Z axis.
    State must be realized to Stage::Position.
    @param state State of the system.
    @param ix The index of the obstacle in this CableSpan.
    @return The Frenet frame at the obstacle's final contact point. **/
    Transform calcCurveSegmentFinalFrenetFrame(
        const State& state,
        CableSpanObstacleIndex ix) const;

    /** Get the arc length of the obstacle's curve segment.
    Returns NaN if the obstacle is not in contact with the path.
    State must be realized to Stage::Position.
    @param state State of the system.
    @param ix The index of the obstacle in this CableSpan.
    @return The arc length. **/
    Real calcCurveSegmentArcLength(
        const State& state,
        CableSpanObstacleIndex ix) const;

    /** Compute points along the obstacle's curve segment at equal length
    intervals.

    The first and last contact point of the curve segment are always included.
    Therefore the minimum allowed number of samples is 2.

    For analytic surfaces the resampled points are computed analytically.
    Otherwise, the points are computed from the internally stored geodesic
    using Hermite interpolation, generally resulting in a good approximation of
    the point at the requested arc lengths.

    When the curve segment is not in contact with the obstacle there is no
    geodesic to sample. In that case all `numSamples` points are emitted
    coincident at the point on the straight cable segment that lies closest to
    the obstacle, so that the number of emitted points stays constant.

    @param state State of the system.
    @param ix The index of the obstacle in this CableSpan.
    @param numSamples The number of resampling points (minimum is 2).
    @param sink Where the resampled points (in ground frame) will be written
    to. **/
    void calcCurveSegmentResampledPoints(
        const State& state,
        CableSpanObstacleIndex ix,
        int numSamples,
        const std::function<void(Vec3 point_G)>& sink) const;

    /** Calculate the unit force exerted by the cable at the specified obstacle
    (in ground frame). The effect of a tensile force applied to the cable can be
    obtained by multiplying the returned unit force by the cable tension. State
    must be realized to Stage::Position.
    @param state State of the system.
    @param ix The index of the obstacle in this CableSpan.
    @param[out] unitForce_G The resulting unit spatial force in ground frame. **/
    void calcCurveSegmentUnitForce(
        const State& state,
        CableSpanObstacleIndex ix,
        SpatialVec& unitForce_G) const;

    ///@}

    /** @name Via point computations */
    ///@{

    /** Compute the location of a via point in the ground frame.
    State must be realized to Stage::Position.
    @param state State of the system.
    @param ix The index of the via point in this CableSpan.
    @return The location of the via point in the ground frame. **/
    Vec3 calcViaPointLocation(
        const State& state,
        CableSpanViaPointIndex ix) const;

    /** Calculate the unit force exerted by the cable at the specified via point
    (in ground frame). The effect of a tensile force applied to the cable can be
    obtained by multiplying the returned unit force by the cable tension. State
    must be realized to Stage::Position.
    @param state State of the system.
    @param ix The index of the via point in this CableSpan.
    @param[out] unitForce_G The resulting unit spatial force in ground frame. **/
    void calcViaPointUnitForce(
        const State& state,
        CableSpanViaPointIndex ix,
        SpatialVec& unitForce_G) const;

    /** Calculate the incoming tangent direction of the cable span at the
    specified via point. The direction points along the path from the origin
    towards the via point. State must be realized to Stage::Position.
    @param state State of the system.
    @param ix The index of the via point in this CableSpan. **/
    UnitVec3 calcViaPointIncomingTangentDirection(
        const State& state,
        CableSpanViaPointIndex ix) const;

    /** Calculate the outgoing tangent direction of the cable span at the
    specified via point. The direction points along the path from the via point
    towards the termination point. State must be
    realized to Stage::Position.
    @param state State of the system.
    @param ix The index of the via point in this CableSpan. **/
    UnitVec3 calcViaPointOutgoingTangentDirection(
        const State& state,
        CableSpanViaPointIndex ix) const;

    ///@}

    /** @cond **/ // Hide from Doxygen.
    class Impl;

private:
    const Impl& getImpl() const
    {
        return *m_impl;
    }

    Impl& updImpl()
    {
        return *m_impl;
    }

    std::shared_ptr<Impl> m_impl;

    friend CableSubsystem;

    // Befriend the helper class for testing the implementation.
    friend CableSubsystemTestHelper;
    /** @endcond **/
};

//==============================================================================
/** This subsystem manages cables spanning between two points in a system.
Each cable is represented by a CableSpan. Obstacles can be added to the cable,
and must be wrapped over. The calculated path will consist of a series of
straight line segments between obstacles, and curved segments (geodesics) over
the obstacles. Force elements defined elsewhere may make use of the cables to
apply forces to the system.

See CableSpan. **/
class SimTK_SIMBODY_EXPORT CableSubsystem : public Subsystem {
public:
    explicit CableSubsystem(MultibodySystem&);

    const MultibodySystem& getMultibodySystem() const;

    /** Get the number of cables being managed by this subsystem.
    These are identified by CableSpanIndex values from 0 to getNumCables()-1.
    This is available after realizeTopology() and does not change subsequently.
    **/
    int getNumCables() const;

    /** Get const access to a particular cable. **/
    const CableSpan& getCable(CableSpanIndex ix) const;

    /** Get writeable access to a particular cable. **/
    CableSpan& updCable(CableSpanIndex ix);

    /** @cond **/ // Hide from Doxygen.
    SimTK_PIMPL_DOWNCAST(CableSubsystem, Subsystem);

    class Impl;
    Impl& updImpl();
    const Impl& getImpl() const;

    // Befriend the helper class for testing the implementation.
    friend CableSubsystemTestHelper;
    /** @endcond **/
};

/** @cond **/ // Hide from Doxygen.
//==============================================================================
/** Helper class for testing correctness of all currently computed paths in a
CableSubsystem.

For each CableSpan's computed path it is checked that:
1. Any curve segment over an obstacle is a correct geodesic.
2. The path error Jacobian matches a perturbation test.

The geodesics and Jacobians are internal to the CableSpan's implementation, we
refer to the following publication to understand their role:

    Scholz, A., Sherman, M., Stavness, I. et al (2015). A fast multi-obstacle
    muscle wrapping method using natural geodesic variations. Multibody System
    Dynamics 36, 195–219.

Consider a bug in the code, then this test is designed to have
high sensitivity (and lower specificity). That is, if you pass, you can rest
assured that all curve segments are indeed geodesics, and that the Jacobian
correctly predicts the local effect of the NaturalGeodesicCorrection on the
path error vector. It is possible to fail this test in the absence of any bugs
by using incompatible configuration parameters; e.g. by setting a very poor
integrator accuracy for the CableSpan, and using a very small perturbation value
in the Jacobian perturbation test. For use in a unit test a high sensitivity
works just fine: If you pass it normally, you should pass it after a code
refactor as well.

Testing each computed path in your simulation is possible, but will criple your
simulation speed.

State must be realized to Stage::Position before testing. **/
class SimTK_SIMBODY_EXPORT CableSubsystemTestHelper {
public:
    /** Construct a CableSubsystemTestHelper that can be used to test a
    CableSubsystem. **/
    CableSubsystemTestHelper();
    ~CableSubsystemTestHelper() noexcept;
    CableSubsystemTestHelper(const CableSubsystemTestHelper&);
    CableSubsystemTestHelper& operator=(const CableSubsystemTestHelper&);
    CableSubsystemTestHelper(CableSubsystemTestHelper&&) noexcept;
    CableSubsystemTestHelper& operator=(CableSubsystemTestHelper&&) noexcept;

    /** Test the paths of all CableSpan registered in a CableSubsystem.
    State must be realized to Stage::Position.
    An exception is thrown when the test fails.
    @param state State of the system.
    @param subsystem CableSubsystem containing all paths to be tested.
    @param testReport Interesting test results will be written to this stream.
    **/
    void testCurrentPath(
        const State& state,
        const CableSubsystem& subsystem,
        std::ostream& testReport) const;

    class Impl;

private:
    std::unique_ptr<Impl> m_impl;
};
/** @endcond **/

} // namespace SimTK

#endif
