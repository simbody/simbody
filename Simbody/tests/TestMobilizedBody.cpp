/* -------------------------------------------------------------------------- *
 *                               Simbody(tm)                                  *
 * -------------------------------------------------------------------------- *
 * This is part of the SimTK biosimulation toolkit originating from           *
 * Simbios, the NIH National Center for Physics-Based Simulation of           *
 * Biological Structures at Stanford, funded under the NIH Roadmap for        *
 * Medical Research, grant U54 GM072970. See https://simtk.org/home/simbody.  *
 *                                                                            *
 * Portions copyright (c) 2008-12 Stanford University and the Authors.        *
 * Authors: Peter Eastman                                                     *
 * Contributors:                                                              *
 *                                                                            *
 * Licensed under the Apache License, Version 2.0 (the "License"); you may    *
 * not use this file except in compliance with the License. You may obtain a  *
 * copy of the License at http://www.apache.org/licenses/LICENSE-2.0.         *
 *                                                                            *
 * Unless required by applicable law or agreed to in writing, software        *
 * distributed under the License is distributed on an "AS IS" BASIS,          *
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.   *
 * See the License for the specific language governing permissions and        *
 * limitations under the License.                                             *
 * -------------------------------------------------------------------------- */

#include "Simbody.h"

using namespace SimTK;
using namespace std;


namespace {

// Helper methods for a mirrored MobilizedBody::Ellipsoid. Mirroring about axis
// k reflects linear quantities measured in F with S=diag(s), s[k]=-1, and
// angular ones with -S, which negates every measure number except the one about
// axis k. Thus
//
//    R_FM -> S R_FM S
//    p_FM -> S p_FM
//    w_FM -> -S w_FM
//
// while the q's, the u's, and N(q) are the same as for a standard joint.
static Vec3 mirrorLinear(const Vec3& v_F, int k) {
    Vec3 out = v_F; out[k] = -out[k]; return out;
}

static Vec3 mirrorAngular(const Vec3& w_F, int k) {
    Vec3 out = -w_F; out[k] = w_F[k]; return out;
}

static Rotation mirrorRotation(const Rotation& R_FM, int k) {
    Mat33 R = R_FM.asMat33();   // element (i,j) picks up s[i]*s[j]
    for (int i = 0; i < 3; ++i)
        if (i != k) { R(k,i) = -R(k,i); R(i,k) = -R(i,k); }
    return Rotation(R, true);
}

static Transform mirrorTransform(const Transform& X_FM, int k) {
    return Transform(mirrorRotation(X_FM.R(), k), mirrorLinear(X_FM.p(), k));
}

static SpatialVec mirrorVelocity(const SpatialVec& V_FM, int k) {
    return SpatialVec(mirrorAngular(V_FM[0], k), mirrorLinear(V_FM[1], k));
}

// Check H_FM and HDot_FM of each mobilizer against finite differences, using
// a State that has been realized through Velocity stage.
static void checkJacobiansByFiniteDifference(
        const MultibodySystem& system, const SimbodyMatterSubsystem& matter,
        const State& state, const MobilizedBody* mobods[2]) {
    // A_GB = Jdot*u, that is, the time derivative of V_GB at constant u.
    Vector_<SpatialVec> A_GB;
    matter.calcBodyAccelerationFromUDot(state,
        Vector(matter.getNumMobilities(), Real(0)), A_GB);

    // Step q along qdot, leaving u alone.
    const Real h = Real(1e-6);
    const Vector q0 = state.getQ(), qdot = state.getQDot();
    State sp = state, sm = state;
    sp.updQ() = q0 + h*qdot;
    sm.updQ() = q0 - h*qdot;
    system.realize(sp, Stage::Velocity);
    system.realize(sm, Stage::Velocity);

    for (int b = 0; b < 2; ++b) {
        const MobilizedBody& mobod = *mobods[b];

        // d/dt X_FM must be V_FM = H_FM*u. The angular velocity comes from
        // Rdot = [w]*R, so [w] = Rdot*~R.
        const Transform& Xp = mobod.getMobilizerTransform(sp);
        const Transform& Xm = mobod.getMobilizerTransform(sm);
        const Mat33 Rdot = (Xp.R().asMat33() - Xm.R().asMat33()) / (2*h);
        const Mat33 wx   = Rdot * ~mobod.getMobilizerTransform(state)
                                        .R().asMat33();
        const SpatialVec V_FM_fd(Vec3(wx(2,1), wx(0,2), wx(1,0)),
                                 (Xp.p() - Xm.p()) / (2*h));
        SimTK_TEST_EQ_TOL(V_FM_fd, mobod.getMobilizerVelocity(state), 1e-6);

        // d/dt V_GB at constant u must be A_GB; this is the HDot_FM check.
        const SpatialVec A_GB_fd =
            (mobod.getBodyVelocity(sp) - mobod.getBodyVelocity(sm)) / (2*h);
        SimTK_TEST_EQ_TOL(A_GB_fd, A_GB[mobod.getMobilizedBodyIndex()],
                          1e-5);
    }
}

}

void testCalculationMethods() {
    
    // Create a system with two bodies.
    
    MultibodySystem system;
    SimbodyMatterSubsystem matter(system);
    GeneralForceSubsystem forces(system);
    Body::Rigid body(MassProperties(1.0, Vec3(0), Inertia(1)));
    MobilizedBody::Free b1(matter.Ground(), body);
    MobilizedBody::Free b2(matter.Ground(), body);
    
    // Set all the state variables to random values.

    system.realizeTopology();
    State state = system.getDefaultState();
    Random::Gaussian random;

    for (int i = 0; i < state.getNY(); ++i)
        state.updY()[i] = random.getValue();

    system.realize(state, Stage::Acceleration);
   
    // Test the low level methods for transforming points and vectors.
    
    const Vec3 point(0.5, 1, -1.5);
    SimTK_TEST_EQ(b1.findStationLocationInGround(state, Vec3(0)), b1.getBodyOriginLocation(state));
    SimTK_TEST_EQ(b1.findStationAtGroundPoint(state, b1.findStationLocationInGround(state, point)), point);
    SimTK_TEST_EQ(b2.findStationAtGroundPoint(state, b1.findStationLocationInGround(state, point)), b1.findStationLocationInAnotherBody(state, point, b2));
    SimTK_TEST_EQ(b2.findStationAtGroundPoint(state, b1.findStationLocationInGround(state, Vec3(0))).norm(), (b1.getBodyOriginLocation(state)-b2.getBodyOriginLocation(state)).norm());
    SimTK_TEST_EQ(b2.findMassCenterLocationInGround(state), b2.findStationLocationInGround(state, b2.getBodyMassCenterStation(state)));
    SimTK_TEST_EQ(b1.expressVectorInGroundFrame(state, Vec3(0)), Vec3(0));
    SimTK_TEST_EQ(b1.expressVectorInGroundFrame(state, point), b1.getBodyRotation(state)*point);
    SimTK_TEST_EQ(b1.expressGroundVectorInBodyFrame(state, b1.expressVectorInGroundFrame(state, point)), point);
    SimTK_TEST_EQ(b2.expressGroundVectorInBodyFrame(state, b1.expressVectorInGroundFrame(state, point)), b1.expressVectorInAnotherBodyFrame(state, point, b2));
    
    // Test the routines for mapping locations, velocities, and accelerations.
    
    Vec3 r, v, a;
    b1.findStationLocationVelocityAndAccelerationInGround(state, point, r, v, a);
    SimTK_TEST_EQ(v, b1.findStationVelocityInGround(state, point));
    SimTK_TEST_EQ(a, b1.findStationAccelerationInGround(state, point));
    {
        Vec3 r2, v2;
        b1.findStationLocationAndVelocityInGround(state, point, r2, v2);
        SimTK_TEST_EQ(r, r2);
        SimTK_TEST_EQ(v, v2);
    }
    SimTK_TEST_EQ(b1.findStationVelocityInGround(state, Vec3(0)), b1.getBodyOriginVelocity(state));
    SimTK_TEST_EQ(b1.findStationAccelerationInGround(state, Vec3(0)), b1.getBodyOriginAcceleration(state));
    SimTK_TEST_EQ(b1.findStationVelocityInGround(state, point), b1.findStationVelocityInAnotherBody(state, point, matter.Ground()));
}

void testFittingMethods() {

    // Define zero and arbitrary transforms and velocities.
    Transform X_FM_zero(Vec3(0));
    SpatialVec V_FM_zero(Vec3(0), Vec3(0));
    Transform X_FM(Rotation(-1.9, Vec3(-3, 2, 4)), Vec3(-0.33, 0.66, -0.99));
    SpatialVec V_FM(Vec3(-3, .4, -.7), Vec3(1, .2, .3));

    // MobilizedBody::Free
    {
        MultibodySystem system;
        SimbodyMatterSubsystem matter(system);
        GeneralForceSubsystem forces(system);
        Body::Rigid body(MassProperties(1.0, Vec3(0), Inertia(1)));

        MobilizedBody::Free mobod(matter.updGround(), body);
        system.realizeTopology();
        State state = system.getDefaultState();

        // Zero transform and velocity.
        mobod.setQToFitTransform(state, X_FM_zero);
        SimTK_TEST_EQ(mobod.getQ(state), Vec7(1, 0, 0, 0, 0, 0, 0));
        mobod.setUToFitVelocity(state, V_FM_zero);
        SimTK_TEST_EQ(mobod.getU(state), Vec6(0));

        // Arbitrary transform and velocity.
        mobod.setQToFitTransform(state, X_FM);
        Quaternion quat = X_FM.R().convertRotationToQuaternion();
        Vec3 trans = X_FM.p();
        SimTK_TEST_EQ(mobod.getQ(state),
            Vec7(quat[0], quat[1], quat[2], quat[3],
                 trans[0], trans[1], trans[2]));
        mobod.setUToFitVelocity(state, V_FM);
        SimTK_TEST_EQ(mobod.getU(state),
            Vec6(V_FM[0][0], V_FM[0][1], V_FM[0][2],
                 V_FM[1][0], V_FM[1][1], V_FM[1][2]));
    }

    // MobilizedBody::CantileverFreeBeam
    {
        MultibodySystem system;
        SimbodyMatterSubsystem matter(system);
        GeneralForceSubsystem forces(system);
        Body::Rigid body(MassProperties(1.0, Vec3(0), Inertia(1)));

        Real length = 1.23;
        MobilizedBody::CantileverFreeBeam mobod(matter.updGround(),
            body, length);
        system.realizeTopology();
        State state = system.getDefaultState();

        // Zero transform and velocity.
        mobod.setQToFitTransform(state, X_FM_zero);
        SimTK_TEST_EQ(mobod.getQ(state), Vec3(0));
        mobod.setUToFitVelocity(state, V_FM_zero);
        SimTK_TEST_EQ(mobod.getU(state), Vec3(0));

        // Check that setting a Z-translation slightly larger or slightly
        // smaller than the beam length produces q = 0.
        mobod.setQToFitTranslation(state, Vec3(0, 0, 0.99 * length));
        SimTK_TEST_EQ(mobod.getQ(state), Vec3(0));
        mobod.setQToFitTranslation(state, Vec3(0, 0, 1.01 * length));
        SimTK_TEST_EQ(mobod.getQ(state), Vec3(0));
        // While we're at it, check that setting the Z-translation to exactly
        // the beam length also produces q = 0.
        mobod.setQToFitTranslation(state, Vec3(0, 0, length));
        SimTK_TEST_EQ(mobod.getQ(state), Vec3(0));

        // Reset the state to the zero transform and velocity.
        mobod.setQToFitTransform(state, X_FM_zero);
        mobod.setUToFitVelocity(state, V_FM_zero);

        // Arbitrary rotation.
        mobod.setQToFitRotation(state, X_FM.R());
        SimTK_TEST_EQ(mobod.getQ(state),
            X_FM.R().convertRotationToBodyFixedXYZ());

        // Arbitrary translation.
        Vec3 q = mobod.getQ(state);
        mobod.setQToFitTranslation(state, X_FM.p());
        // Based on RBNodeCantileverFreeBeam::setQToFitTranslationImpl().
        const UnitVec3 e(X_FM.p());
        const Real latitude = std::atan2(-e[1], e[2]);
        const Real longitude = std::atan2(e[0], e[2]);
        Real spin = q[2]; // q2 value *prior* to fitting the translation
        const Rotation R_FM =
            Rotation(SpaceRotationSequence, latitude, XAxis, longitude, YAxis) *
            Rotation(spin, ZAxis);
        SimTK_TEST_EQ(mobod.getQ(state), R_FM.convertRotationToBodyFixedXYZ());

        // Arbitrary transform.
        mobod.setQToFitTransform(state, X_FM);
        // Should be the same as the translation fitting above.
        SimTK_TEST_EQ(mobod.getQ(state), R_FM.convertRotationToBodyFixedXYZ());

        // Arbitrary angular velocity.
        q = mobod.getQ(state); // update q to the current value in the state
        mobod.setUToFitAngularVelocity(state, V_FM[0]);
        // Based on RBNodeCantileverFreeBeam::setUToFitAngularVelocityImpl().
        const Vec2 cosxy(std::cos(q[0]), std::cos(q[1]));
        const Vec2 sinxy(std::sin(q[0]), std::sin(q[1]));
        const Real oocosy = 1 / cosxy[1];
        Vec3 qdot = Rotation::convertAngVelInParentToBodyXYZDot(
            cosxy, sinxy, oocosy, V_FM[0]);
        SimTK_TEST_EQ(mobod.getU(state), qdot);

        // Arbitrary linear velocity.
        Vec3 u = mobod.getU(state); // get the current u, prior to fitting
        mobod.setUToFitLinearVelocity(state, V_FM[1]);

        // Based on RBNodeCantileverFreeBeam::setUToFitLinearVelocityImpl().
        Matrix m(3, 2, 0.0);
        m(0, 1) = (2.0 / 3.0) * length;
        m(1, 0) = -m(0, 1);
        m(2, 0) = -(8.0 / 15.0) * length * q[0];
        m(2, 1) = -(8.0 / 15.0) * length * q[1];

        // Solve for qdot0 and qdot1 via least squares.
        FactorQTZ qtz(m);
        Vector b(3, 0.0);
        b[0] = V_FM[1][0];
        b[1] = V_FM[1][1];
        b[2] = V_FM[1][2];
        Vector x(2, 0.0);
        qtz.solve(b, x);

        // Should match the qdot0 and qdot1 we solved for above, plus the
        // current value of u2.
        qdot = Vec3(x[0], x[1], u[2]);
        SimTK_TEST_EQ(mobod.getU(state), qdot);

        // Arbitrary velocity.
        mobod.setUToFitVelocity(state, V_FM);
        // Should be the same as the linear velocity fitting above.
        SimTK_TEST_EQ(mobod.getU(state), qdot);
    }

    // Mirrored MobilizedBody::Ellipsoid.
    for (int useEulerAngles = 0; useEulerAngles <= 1; ++useEulerAngles)
    for (int k = 0; k < 3; ++k) {
        MultibodySystem system;
        SimbodyMatterSubsystem matter(system);
        GeneralForceSubsystem forces(system);
        Body::Rigid body(MassProperties(1.0, Vec3(0), Inertia(1)));

        const Vec3 radii(0.8, 1.5, 1.0);
        MobilizedBody::Ellipsoid standard(matter.updGround(), body, radii);
        MobilizedBody::Ellipsoid mirrored(matter.updGround(), body, radii,
                                          CoordinateAxis(k));

        // setDefaultRotation() requires the actual R_FM, so it must store the
        // unmirrored rotation and report the mirrored one back.
        mirrored.setDefaultRotation(X_FM.R());
        standard.setDefaultRotation(mirrorRotation(X_FM.R(), k));
        SimTK_TEST_EQ(mirrored.getDefaultRotation(), X_FM.R());
        SimTK_TEST_EQ(mirrored.getDefaultQ().asVec4(),
                      standard.getDefaultQ().asVec4());

        system.realizeTopology();
        State state = system.getDefaultState();
        matter.setUseEulerAngles(state, useEulerAngles != 0);
        system.realizeModel(state);

        // Rotations can be represented exactly by the q's, so R_FM must return
        // exactly.
        mirrored.setQToFitRotation(state, X_FM.R());
        system.realize(state, Stage::Position);
        SimTK_TEST_EQ(mirrored.getMobilizerTransform(state).R(), X_FM.R());

        // Check that mirrored and standard joints produced identical
        // coordinates.
        standard.setQToFitTransform(state, X_FM);
        mirrored.setQToFitTransform(state, mirrorTransform(X_FM, k));
        standard.setUToFitVelocity(state, V_FM);
        mirrored.setUToFitVelocity(state, mirrorVelocity(V_FM, k));
        // Ellipsoid::getQ() returns a quaternion (Vec4) and asserts nq==4,
        // so use the generic accessor which works for Euler angles too.
        SimTK_TEST_EQ(mirrored.getQAsVector(state),
                      standard.getQAsVector(state));
        SimTK_TEST_EQ(mirrored.getU(state), standard.getU(state));

        system.realize(state, Stage::Velocity);
        SimTK_TEST_EQ(mirrored.getMobilizerTransform(state),
            mirrorTransform(standard.getMobilizerTransform(state), k));
        SimTK_TEST_EQ(mirrored.getMobilizerVelocity(state),
            mirrorVelocity(standard.getMobilizerVelocity(state), k));
    }

    // Check that setQToFitTranslation() aims M's z axis at a requested
    // direction for an unmirrored ellipsoid. Also, check that
    // setUToFitLinearVelocity() can fit exactly the component of a target
    // velocity that is tangent to the ellipsoid.
    {
        MultibodySystem system;
        SimbodyMatterSubsystem matter(system);
        GeneralForceSubsystem forces(system);
        Body::Rigid body(MassProperties(1.0, Vec3(0), Inertia(1)));

        // Use directions that caused fitting errors previous to changes in
        // PR #875: anything with z < 0, where its second atan2 landed in the
        // wrong branch and anything near +/-Fx, where the second angle passed
        // through +/-90 degrees.
        const Vec3 dirs[] = {Vec3( 0.3, -0.5,  0.8), Vec3( 0.3, -0.5, -0.8),
                             Vec3( 0.0,  0.0, -1.0), Vec3( 0.98, 0.1,  0.17),
                             Vec3(-0.98, 0.1, -0.17), Vec3( 1.0, 0.0,  0.0),
                             Vec3( 1.0,  0.0, 1e-9), Vec3(-1.0, 0.0, 1e-9)};

        // Test both a spherical joint and a true ellipsoid joint.
        const Vec3 shapes[2] = {Vec3(1, 1, 1), Vec3(0.8, 1.5, 1.0)};
        for (int sh = 0; sh < 2; ++sh) {
            const Vec3& radii = shapes[sh];
            MobilizedBody::Ellipsoid mobod(matter.updGround(), body, radii);
            system.realizeTopology();
            State state = system.getDefaultState();
            system.realizeModel(state);

            for (const Vec3& dir : dirs) {
                // Test setQToFitTranslation()
                // ---------------------------
                const UnitVec3 want(dir);
                mobod.setQToFitTranslation(state, dir);
                system.realize(state, Stage::Position);
                const Transform& X_FM = mobod.getMobilizerTransform(state);
                const Vec3& p = X_FM.p();

                // The M origin lands on the requested ray, whatever the shape.
                SimTK_TEST_EQ(UnitVec3(p).asVec3(), want.asVec3());

                // Its distance along that ray is set by the surface.
                SimTK_TEST_EQ(square(p[0]/radii[0]) + square(p[1]/radii[1])
                            + square(p[2]/radii[2]), Real(1));

                // Test setUToFitLinearVelocity()
                // ------------------------------
                // setUToFitLinearVelocity() must reproduce any velocity the
                // joint can actually produce for either shape. First, create a
                // target linear velocity.
                mobod.setU(state, Vec3(1.3, -0.7, 0.9));
                system.realize(state, Stage::Velocity);
                const Vec3 vTarget = mobod.getMobilizerVelocity(state)[1];

                // Set a new set of generalized speeds and calculate the spin
                // and Mz.
                mobod.setU(state, Vec3(-0.2, 0.5, -1.1));
                system.realize(state, Stage::Velocity);
                const Vec3 Mz(X_FM.z());
                const Real spin = dot(mobod.getU(state), Mz);

                // Check that we can use setUToFitLinearVelocity() to reproduce
                // the target velocity.
                mobod.setUToFitLinearVelocity(state, vTarget);
                system.realize(state, Stage::Velocity);
                SimTK_TEST_EQ(mobod.getMobilizerVelocity(state)[1], vTarget);

                // The spin should not have changed since it should have no
                // effect on the linear velocity, v_FM.
                SimTK_TEST_EQ(dot(mobod.getU(state), Mz), spin);
            }
        }
    }
}

void testWeld() {
    MultibodySystem system;
    SimbodyMatterSubsystem matter(system);
    GeneralForceSubsystem forces(system);
    Force::UniformGravity gravity(forces, matter, Vec3(0, -1, 0));
    Body::Rigid body(MassProperties(1.0, Vec3(0), Inertia(1)));
    
    // Create two pendulums, each with two welded bodies.  One uses a Weld MobilizedBody,
    // and the other uses a Weld constraint.
    
    Transform inboard(Vec3(0.1, 0.5, -1));
    Transform outboard(Vec3(0.2, -0.2, 0));
    MobilizedBody::Ball p1(matter.updGround(), Vec3(0), body, Vec3(0, 1, 0));
    MobilizedBody::Ball p2(matter.updGround(), Vec3(0), body, Vec3(0, 1, 0));
    MobilizedBody::Weld c1(p1, inboard, body, outboard);
    MobilizedBody::Free c2(p2, inboard, body, outboard);
    Constraint::Weld constraint(p2, inboard, c2, outboard);

    // It is not a general test unless the Weld mobilizer has children!
    MobilizedBody::Pin wchild1(c1, inboard, body, outboard);
    MobilizedBody::Pin wchild2(c2, inboard, body, outboard);
    Force::MobilityLinearSpring(forces, wchild1, 0, 1000, 0);
    Force::MobilityLinearSpring(forces, wchild2, 0, 1000, 0);

    State state = system.realizeTopology();
    p1.setU(state, Vec3(1, 2, 3));
    p2.setU(state, Vec3(1, 2, 3));
    system.realize(state, Stage::Velocity);
    system.project(state, 1e-10);

    SimTK_TEST_EQ(c1.getBodyTransform(state), c2.getBodyTransform(state));
    SimTK_TEST_EQ(c1.getBodyVelocity(state), c2.getBodyVelocity(state));
    
    // Simulate it and see if both pendulums behave identically.
    
    RungeKuttaMersonIntegrator integ(system);
    TimeStepper ts(system, integ);
    ts.initialize(state);
    ts.stepTo(5);
    system.realize(integ.getState(), Stage::Velocity);
    SimTK_TEST_EQ_TOL(c1.getBodyTransform(integ.getState()), 
                      c2.getBodyTransform(integ.getState()), 1e-10);
    SimTK_TEST_EQ_TOL(c1.getBodyVelocity(integ.getState()), 
                      c2.getBodyVelocity(integ.getState()), 1e-10);
}


// Create two pendulums with gimbal joints, one where the gimbals are faked
// with a series of pin joints that should provide identical generalized
// coordinates and speeds (we're expecting the new gimbal definition in which
// the generalized speeds are the Euler angle derivatives).

void testGimbal() {
    MultibodySystem system;
    SimbodyMatterSubsystem matter(system);
    GeneralForceSubsystem forces(system);
    Force::UniformGravity gravity(forces, matter, Vec3(0, -9.81, 0));
    Body::Rigid lumpy(MassProperties(3.1, Vec3(.1, .2, .3), 
                      UnitInertia(1.2,1.1,1.3,.01,.02,.03)));
    Body::Rigid massless(MassProperties(0,Vec3(0),UnitInertia(0)));
    
    Vec3 inboard(0.1, 0.5, -1);
    Vec3 outboard(0.2, -0.2, 0);
    MobilizedBody::Gimbal p1(matter.updGround(), inboard, lumpy, outboard);

    Rotation axisX(Pi/2, YAxis); // rotate z into x
    Rotation axisY(-Pi/2, XAxis); // rotate z into y
    Rotation axisZ; // leave z where it is
    MobilizedBody::Pin dummy1(matter.updGround(), Transform(axisX,inboard),
        massless, Transform(axisX, Vec3(0)));
    MobilizedBody::Pin dummy2(dummy1, Transform(axisY, Vec3(0)),
        massless, Transform(axisY, Vec3(0)));
    MobilizedBody::Pin p2(dummy2, Transform(axisZ, Vec3(0)),
        lumpy, Transform(axisZ, outboard));

    MobilizedBody::Weld c1(p1, inboard, lumpy, outboard);
    MobilizedBody::Weld c2(p2, inboard, lumpy, outboard);

    c1.addBodyDecoration(Transform(), DecorativeBrick(.1*Vec3(1,2,3))
        .setColor(Cyan).setOpacity(0.2));
    c2.addBodyDecoration(Transform(), DecorativeBrick(.1*Vec3(1,2,3))
        .setColor(Red).setRepresentation(DecorativeGeometry::DrawWireframe));

    //Visualizer viz(system); viz.setBackgroundType(Visualizer::SolidColor);
    //system.addEventReporter(new Visualizer::Reporter(viz, 1./30));

    State state = system.realizeTopology();
    p1.setQ(state, Vec3(.1,.2,.3));
    dummy1.setAngle(state, .1);
    dummy2.setAngle(state, .2);
    p2.setAngle(state, .3);

    p1.setU(state, Vec3(1, 2, 3));
    dummy1.setRate(state, 1);
    dummy2.setRate(state, 2);
    p2.setRate(state, 3);

    system.realize(state, Stage::Velocity);
    system.project(state, 1e-10);

    SimTK_TEST_EQ(c1.getBodyTransform(state), c2.getBodyTransform(state));
    SimTK_TEST_EQ(c1.getBodyVelocity(state), c2.getBodyVelocity(state));
    
    // Simulate it and see if both pendulums behave identically.
    
    RungeKuttaMersonIntegrator integ(system);
    TimeStepper ts(system, integ);
    ts.initialize(state);
    ts.stepTo(5);
    system.realize(integ.getState(), Stage::Velocity);
    SimTK_TEST_EQ_TOL(c1.getBodyTransform(integ.getState()), 
                  c2.getBodyTransform(integ.getState()), 1e-10);
    SimTK_TEST_EQ_TOL(c1.getBodyVelocity(integ.getState()), 
                      c2.getBodyVelocity(integ.getState()), 1e-10);
}


// Create two pendulums with bushing joints, one where the bushings are faked
// with a Cartesian (3 sliders) and a series of pin joints that should provide 
// identical generalized coordinates and speeds, except that the translational
// coordinates are the last three q's for the bushing but are interpreted as
// translating first, then rotating.

void testBushing() {
    MultibodySystem system;
    SimbodyMatterSubsystem matter(system);
    GeneralForceSubsystem forces(system);
    Force::UniformGravity gravity(forces, matter, Vec3(0, -9.81, 0));
    Body::Rigid lumpy(MassProperties(3.1, Vec3(.1, .2, .3), 
                      UnitInertia(1.2,1.1,1.3,.01,.02,.03)));
    Body::Rigid massless(MassProperties(0,Vec3(0),UnitInertia(0)));
    
    Vec3 inboard(0.1, 0.5, -1);
    Vec3 outboard(0.2, -0.2, 0);
    MobilizedBody::Bushing p1(matter.updGround(), inboard, lumpy, outboard);

    Rotation axisX(Pi/2, YAxis); // rotate z into x
    Rotation axisY(-Pi/2, XAxis); // rotate z into y
    Rotation axisZ; // leave z where it is
    MobilizedBody::Translation dummy0(matter.updGround(), inboard,
        massless, Transform());
    MobilizedBody::Pin dummy1(dummy0, Transform(axisX,Vec3(0)),
        massless, Transform(axisX, Vec3(0)));
    MobilizedBody::Pin dummy2(dummy1, Transform(axisY, Vec3(0)),
        massless, Transform(axisY, Vec3(0)));
    MobilizedBody::Pin p2(dummy2, Transform(axisZ, Vec3(0)),
        lumpy, Transform(axisZ, outboard));

    MobilizedBody::Weld c1(p1, inboard, lumpy, outboard);
    MobilizedBody::Weld c2(p2, inboard, lumpy, outboard);

    c1.addBodyDecoration(Transform(), DecorativeBrick(.1*Vec3(1,2,3))
        .setColor(Cyan).setOpacity(0.2));
    c2.addBodyDecoration(Transform(), DecorativeBrick(.1*Vec3(1,2,3))
        .setColor(Red).setRepresentation(DecorativeGeometry::DrawWireframe));

    //Visualizer viz(system); viz.setBackgroundType(Visualizer::SolidColor);
    //system.addEventReporter(new Visualizer::Reporter(viz, 1./30));

    State state = system.realizeTopology();
    p1.setQ(state, Vec6(.1,.2,.3,1,2,3));
    dummy0.setTranslation(state, Vec3(1,2,3));
    dummy1.setAngle(state, .1);
    dummy2.setAngle(state, .2);
    p2.setAngle(state, .3);

    p1.setU(state, Vec6(1, 2, 3, -.1, -.2, -.3));
    dummy0.setVelocity(state, Vec3(-.1, -.2, -.3));
    dummy1.setRate(state, 1);
    dummy2.setRate(state, 2);
    p2.setRate(state, 3);

    system.realize(state, Stage::Velocity);
    system.project(state, 1e-10);

    SimTK_TEST_EQ(c1.getBodyTransform(state), c2.getBodyTransform(state));
    SimTK_TEST_EQ(c1.getBodyVelocity(state), c2.getBodyVelocity(state));
    
    // Simulate it and see if both pendulums behave identically.
    
    RungeKuttaMersonIntegrator integ(system);
    TimeStepper ts(system, integ);
    ts.initialize(state);
    ts.stepTo(5);
    system.realize(integ.getState(), Stage::Velocity);
    SimTK_TEST_EQ_TOL(c1.getBodyTransform(integ.getState()), 
                  c2.getBodyTransform(integ.getState()), 1e-10);
    SimTK_TEST_EQ_TOL(c1.getBodyVelocity(integ.getState()), 
                      c2.getBodyVelocity(integ.getState()), 1e-10);
}

// A helper function to replicate the translation-rotational coupling of
// MobilizedBody::CantileverFreeBeam associated with X and Y beam deflections.
class BeamDeflectionFunction : public Function {
public:
    BeamDeflectionFunction(const Real& beamLength, bool negate) {
        m_deflectionCoefficient = (2.0 / 3.0) * beamLength;
        m_sign = negate ? -1.0 : 1.0;
    }

    Real calcValue(const Vector& x) const override {
        return x[0] + m_sign * m_deflectionCoefficient * x[1];
    }

    Real calcDerivative(const Array_<int>& derivComponents,
            const Vector& x) const override {
        if (derivComponents.size() == 1) {
            if (derivComponents[0] == 0) {
                return 1;
            } else if (derivComponents[0] == 1) {
                return m_sign * m_deflectionCoefficient;
            }
        }
        return 0;

    }

    int getArgumentSize() const override {
        return 2;
    }

    int getMaxDerivativeOrder() const override {
        return 2;
    }

private:
    Real m_deflectionCoefficient;
    Real m_sign;
};

// A helper function to replicate the translation-rotational coupling of
// MobilizedBody::CantileverFreeBeam associated with Z beam displacement.
class BeamDisplacementFunction : public Function {
public:
    BeamDisplacementFunction(const Real& beamLength) :
            m_beamLength(beamLength) {
        m_displacementCoefficient = (4.0 / 15.0) * m_beamLength;
    }

    Real calcValue(const Vector& x) const override {
        return x[0] - m_beamLength +
            m_displacementCoefficient * (x[1]*x[1] + x[2]*x[2]);
    }

    Real calcDerivative(const Array_<int>& derivComponents,
            const Vector& x) const override {
        if (derivComponents.size() == 1) {
            if (derivComponents[0] == 0) {
                return 1;
            } else if (derivComponents[0] == 1) {
                return m_displacementCoefficient * 2 * x[1];
            } else if (derivComponents[0] == 2) {
                return m_displacementCoefficient * 2 * x[2];
            }
        } else if (derivComponents.size() == 2) {
            if (derivComponents[0] == 1 && derivComponents[1] == 1) {
                return 2 * m_displacementCoefficient;
            } else if (derivComponents[0] == 2 && derivComponents[1] == 2) {
                return 2 * m_displacementCoefficient;
            } else {
                return 0;
            }
        }
        return 0;
    }

    int getArgumentSize() const override {
        return 3;
    }

    int getMaxDerivativeOrder() const override {
        return 2;
    }

private:
    Real m_beamLength;
    Real m_displacementCoefficient;
};

// Create two pendulums with cantilever-free beam joints, one where the
// cantilever-free beam is faked with a MobilizedBody::Gimbal and a
// MobilizedBody::Translation where the translational coordinates are coupled
// to the rotational coordinates via a Constraint::CoordinateCoupler using the
// same beam equations relationships as the MobilizedBody::CantileverFreeBeam.
// Both pendulums should provide identical generalized coordinates and speeds.
void testCantileverFreeBeam() {

    // Define the system.
    MultibodySystem system;
    SimbodyMatterSubsystem matter(system);
    GeneralForceSubsystem forces(system);
    Force::UniformGravity gravity(forces, matter, Vec3(0, -9.81, 0));

    // Mass properties and mobilizer frames.
    Body::Rigid lumpy(MassProperties(3.1, Vec3(.1, .2, .3),
                      UnitInertia(1.2, 1.1, 1.3, .01, .02, .03)));
    Body::Rigid massless(MassProperties(0,Vec3(0),UnitInertia(0)));
    Transform inboard(Vec3(0.1, 0.5, -1));
    Transform outboard(Vec3(0.2, -0.2, 0));

    // Undeflected beam length.
    Real length = 1.23;

    // The first pendulum with the true cantilever-free beam mobilizer.
    MobilizedBody::CantileverFreeBeam pendulum1(matter.updGround(), inboard,
        lumpy, outboard, length);

    // The second pendulum with the faked cantilever-free beam mobilizer.
    MobilizedBody::Translation dummy(matter.updGround(), inboard,
        massless, Transform());
    MobilizedBody::Gimbal pendulum2(dummy, Transform(),
        lumpy, outboard);

    // Coupling of X translation with Y rotation.
    std::vector<MobilizedBodyIndex> mobilizers(2);
    std::vector<MobilizerQIndex> coordinates(2);
    mobilizers[0]  = dummy.getMobilizedBodyIndex();
    mobilizers[1]  = pendulum2.getMobilizedBodyIndex();
    coordinates[0] = MobilizerQIndex(0); // X translation
    coordinates[1] = MobilizerQIndex(1); // Y rotation
    Constraint::CoordinateCoupler coupler1(matter,
        new BeamDeflectionFunction(length, true), mobilizers, coordinates);

    // Coupling of Y translation with X rotation.
    mobilizers[0]  = dummy.getMobilizedBodyIndex();
    mobilizers[1]  = pendulum2.getMobilizedBodyIndex();
    coordinates[0] = MobilizerQIndex(1); // Y translation
    coordinates[1] = MobilizerQIndex(0); // X rotation
    Constraint::CoordinateCoupler coupler2(matter,
        new BeamDeflectionFunction(length, false), mobilizers, coordinates);

    // Coupling of Z translation with X and Y rotations.
    std::vector<MobilizedBodyIndex> mobilizers3(3);
    std::vector<MobilizerQIndex> coordinates3(3);
    mobilizers3[0]  = dummy.getMobilizedBodyIndex();
    mobilizers3[1]  = pendulum2.getMobilizedBodyIndex();
    mobilizers3[2]  = pendulum2.getMobilizedBodyIndex();
    coordinates3[0] = MobilizerQIndex(2); // Z translation
    coordinates3[1] = MobilizerQIndex(0); // X rotation
    coordinates3[2] = MobilizerQIndex(1); // Y rotation
    Constraint::CoordinateCoupler coupler3(matter,
        new BeamDisplacementFunction(length), mobilizers3, coordinates3);

    // Test bodies.
    MobilizedBody::Weld c1(pendulum1, inboard, lumpy, outboard);
    MobilizedBody::Weld c2(pendulum2, inboard, lumpy, outboard);
    c1.addBodyDecoration(Transform(), DecorativeBrick(.1*Vec3(1,2,3))
        .setColor(Cyan).setOpacity(0.2));
    c2.addBodyDecoration(Transform(), DecorativeBrick(.1*Vec3(1,2,3))
        .setColor(Red).setRepresentation(DecorativeGeometry::DrawWireframe));

    // Visualizer viz(system);
    // viz.setBackgroundType(Visualizer::SolidColor);
    // system.addEventReporter(new Visualizer::Reporter(viz, 1./30));

    // Construct the system, prescribe the motion of the second pendulum,
    // realize the system to the velocity stage, and project coordinates.
    State state = system.realizeTopology();
    pendulum2.setQ(state, Vec3(0.1, 0.2, 0.3));
    pendulum2.setU(state, Vec3(-0.1, -0.2, -0.3));
    system.realize(state, Stage::Velocity);
    system.project(state, 1e-10);

    // Now that constraints are satisfied for the second pendulum, set the
    // coordinates of the first pendulum to match the coordinates of the second
    // pendulum. This will guarantee that the kinematics of both pendulums are
    // identical.
    pendulum1.setQ(state, pendulum2.getQ(state));
    pendulum1.setU(state, pendulum2.getU(state));
    system.realize(state, Stage::Velocity);
    // Project again, just to be sure.
    system.project(state, 1e-10);

    // Check that the state is identical.
    SimTK_TEST_EQ(pendulum1.getQ(state), pendulum2.getQ(state));
    SimTK_TEST_EQ(pendulum1.getU(state), pendulum2.getU(state));

    // Check that the body transforms and velocities are identical.
    SimTK_TEST_EQ_TOL(c1.getBodyTransform(state),
        c2.getBodyTransform(state), 1e-10);
    SimTK_TEST_EQ_TOL(c1.getBodyVelocity(state),
        c2.getBodyVelocity(state), 1e-10);

    // Simulate it and see if both pendulums behave identically.
    RungeKuttaMersonIntegrator integ(system);
    integ.setAccuracy(1e-10);
    integ.setConstraintTolerance(1e-10);
    TimeStepper ts(system, integ);
    ts.initialize(state);
    ts.stepTo(5);
    system.realize(integ.getState(), Stage::Velocity);
    SimTK_TEST_EQ_TOL(c1.getBodyTransform(integ.getState()),
                      c2.getBodyTransform(integ.getState()), 1e-10);
    SimTK_TEST_EQ_TOL(c1.getBodyVelocity(integ.getState()),
                      c2.getBodyVelocity(integ.getState()), 1e-10);
}

// Create a pendulum system with a cantilever-free beam joints, and simulate it
// given a non-zero initial angle (for the X-rotation only, so we don't run into
// a singularity) and check that the energy is conserved at regular intervals.
void testCantileverFreeBeamEnergyConservation() {

    // Define the system.
    MultibodySystem system;
    SimbodyMatterSubsystem matter(system);
    GeneralForceSubsystem forces(system);
    Force::UniformGravity gravity(forces, matter, Vec3(0, -9.81, 0));

    // Mass properties.
    Body::Rigid body(MassProperties(1.0, Vec3(0), Inertia(1)));

    // Undeflected beam length.
    Real length = 1.23;

    // Define the pendulum using a cantilever-free beam mobilizer.
    MobilizedBody::CantileverFreeBeam pendulum(
        matter.updGround(), Transform(Rotation(Pi/2, XAxis)),
        body, Transform(), length);
    pendulum.addBodyDecoration(Transform(), DecorativeSphere(0.05)
        .setColor(Cyan).setOpacity(0.2));

    // Visualizer viz(system);
    // viz.setBackgroundType(Visualizer::SolidColor);
    // system.addEventReporter(new Visualizer::Reporter(viz, 1./30));

    // Initialize the system, set the initial state, and calculate the initial
    // energy.
    State state = system.realizeTopology();
    pendulum.setQ(state, Vec3(Pi/2, 0.0, 0.0));
    system.realize(state, Stage::Dynamics);
    const Real initialEnergy = system.calcEnergy(state);

    // Create a time stepper instance.
    RungeKuttaMersonIntegrator integ(system);
    integ.setAccuracy(1e-10);
    TimeStepper ts(system, integ);
    ts.initialize(state);

    // Simulate the system and check that the energy is conserved at regular
    // intervals.
    Real dt = 1e-2;
    Real time = 0.0;
    for (int i = 0; i < 1000; ++i) {
        time += dt;
        ts.stepTo(time);
        const State& s = ts.getState();
        SimTK_TEST_EQ_TOL(initialEnergy, system.calcEnergy(s), 1e-8);
    }
}


// A mirrored Ellipsoid driven by the same q and u as a standard one must
// produce exactly the reflected cross-mobilizer transform and velocity, and
// must not affect qdot=N(q)*u.
void testMirroredEllipsoid() {
    const Vec3 radii(0.8, 1.5, 1.0);
    const Transform X_PF(Rotation(0.3, Vec3(1,-2,3)), Vec3(0.1, 0.5, -1));
    const Transform X_BM(Rotation(-0.7, Vec3(2,1,-1)), Vec3(0.2, -0.2, 0.05));

    for (int useEulerAngles = 0; useEulerAngles <= 1; ++useEulerAngles)
    for (int k = 0; k < 3; ++k) {
        MultibodySystem system;
        SimbodyMatterSubsystem matter(system);
        Body::Rigid body(MassProperties(3.1, Vec3(.1, .2, .3),
                         UnitInertia(1.2, 1.1, 1.3, .01, .02, .03)));

        MobilizedBody::Ellipsoid standard(matter.updGround(), X_PF,
                                          body, X_BM, radii);
        MobilizedBody::Ellipsoid mirrored(matter.updGround(), X_PF,
                                          body, X_BM, radii, CoordinateAxis(k));

        // Interface tests for mirroring.
        SimTK_TEST(!standard.isMirrored());
        SimTK_TEST(mirrored.isMirrored());
        SimTK_TEST(mirrored.getMirrorAxis() == CoordinateAxis(k));

        // setMirrorAxis() and clearMirrorAxis() must report the same mirroring
        // state as the constructors.
        standard.setMirrorAxis(CoordinateAxis(k));
        SimTK_TEST(standard.isMirrored());
        SimTK_TEST(standard.getMirrorAxis() == CoordinateAxis(k));
        standard.clearMirrorAxis();
        SimTK_TEST(!standard.isMirrored());

        // Initialize the system.
        system.realizeTopology();
        State state = system.getDefaultState();
        matter.setUseEulerAngles(state, useEulerAngles != 0);
        system.realizeModel(state);

        // Put the standard joint somewhere arbitrary and copy its coordinates
        // onto the mirrored one.
        standard.setQToFitRotation(state, Rotation(Pi/5, Vec3(1.1,-2.2,3.4)));
        standard.setUToFitAngularVelocity(state, Vec3(-3, .4, -.7));
        const int nq = standard.getNumQ(state);
        const int nu = standard.getNumU(state);
        const QIndex qs = standard.getFirstQIndex(state);
        const QIndex qm = mirrored.getFirstQIndex(state);
        const UIndex us = standard.getFirstUIndex(state);
        const UIndex um = mirrored.getFirstUIndex(state);
        for (int i = 0; i < nq; ++i) state.updQ()[qm+i] = state.getQ()[qs+i];
        for (int i = 0; i < nu; ++i) state.updU()[um+i] = state.getU()[us+i];
        system.realize(state, Stage::Velocity);

        // Compare transforms and spatial velocities.
        const Transform&  X_FM_std = standard.getMobilizerTransform(state);
        const Transform&  X_FM_mir = mirrored.getMobilizerTransform(state);
        const SpatialVec& V_FM_std = standard.getMobilizerVelocity(state);
        const SpatialVec& V_FM_mir = mirrored.getMobilizerVelocity(state);
        SimTK_TEST_EQ(X_FM_mir, mirrorTransform(X_FM_std, k));
        SimTK_TEST_EQ(V_FM_mir, mirrorVelocity(V_FM_std, k));

        // The mirrored M origin must still lie on the ellipsoid surface.
        const Vec3 p = X_FM_mir.p();
        SimTK_TEST_EQ(square(p[0]/radii[0]) + square(p[1]/radii[1])
                                            + square(p[2]/radii[2]), Real(1));

        // The generalized speeds remain those of the standard joint, so the
        // mirrored joint's actual angular velocity is -S*u.
        const Vec3 u = Vec3::getAs(&state.getU()[um]);
        SimTK_TEST_EQ(V_FM_std[0], u);
        SimTK_TEST_EQ(V_FM_mir[0], mirrorAngular(u, k));

        // N(q) is unaffected by mirroring, so with identical q and u the two
        // joints must produce identical qdot.
        for (int i = 0; i < standard.getNumQ(state); ++i)
            SimTK_TEST_EQ(state.getQDot()[qm+i], state.getQDot()[qs+i]);
    }
}

// Check H_FM and HDot_FM of a mirrored Ellipsoid against finite differences,
// first with the default radii and then after changing the radii in an
// already-realized State.
void testMirroredEllipsoidJacobians() {
    const Transform X_PF(Rotation(0.3, Vec3(1,-2,3)), Vec3(0.1, 0.5, -1));
    const Transform X_BM(Rotation(-0.7, Vec3(2,1,-1)), Vec3(0.2, -0.2, 0.05));

    for (int useEulerAngles = 0; useEulerAngles <= 1; ++useEulerAngles)
    for (int k = 0; k < 3; ++k) {
        MultibodySystem system;
        SimbodyMatterSubsystem matter(system);
        Body::Rigid body(MassProperties(3.1, Vec3(.1,.2,.3),
                         UnitInertia(1.2,1.1,1.3,.01,.02,.03)));

        // Two mirrored ellipsoids in series, so that the second one's F frame
        // is moving and the velocity Jacobian terms couple across bodies.
        MobilizedBody::Ellipsoid mobod1(matter.updGround(), X_PF, body, X_BM,
                                        Vec3(0.8, 1.5, 1.0), CoordinateAxis(k));
        MobilizedBody::Ellipsoid mobod2(mobod1, X_BM, body, X_PF,
                                        Vec3(1.4, 0.6, 0.9), CoordinateAxis(k));

        system.realizeTopology();
        State state = system.getDefaultState();
        matter.setUseEulerAngles(state, useEulerAngles != 0);
        system.realizeModel(state);

        mobod1.setQToFitRotation(state, Rotation(Pi/5, Vec3(1.1,-2.2,3.4)));
        mobod2.setQToFitRotation(state, Rotation(-1.1, Vec3(-3, 2, 4)));
        mobod1.setUToFitAngularVelocity(state, Vec3(-3, .4, -.7));
        mobod2.setUToFitAngularVelocity(state, Vec3(1.3, -2.1, .9));
        system.realize(state, Stage::Velocity);

        const MobilizedBody* mobods[2] = {&mobod1, &mobod2};
        checkJacobiansByFiniteDifference(system, matter, state, mobods);

        // Change the radii (non-uniformly, so this is not just a rescaling)
        // in the already-realized State. This must invalidate Instance stage,
        // so that re-realizing recomputes X_FM, H_FM, and HDot_FM with the new
        // radii rather than reusing the cached results from the defaults.
        mobod1.setRadii(state, Vec3(0.3, 0.9, 1.7));
        mobod2.setRadii(state, Vec3(0.5, 1.2, 0.4));
        SimTK_TEST(state.getSystemStage() < Stage::Instance);
        system.realize(state, Stage::Velocity);
        checkJacobiansByFiniteDifference(system, matter, state, mobods);
    }
}

// Check H_FM and HDot_FM of a CantileverFreeBeam against finite differences,
// first with the default lengths and then after changing the lengths in an
// already-realized State.
void testCantileverFreeBeamJacobians() {
    const Transform X_PF(Rotation(0.3, Vec3(1,-2,3)), Vec3(0.1, 0.5, -1));
    const Transform X_BM(Rotation(-0.7, Vec3(2,1,-1)), Vec3(0.2, -0.2, 0.05));

    MultibodySystem system;
    SimbodyMatterSubsystem matter(system);
    Body::Rigid body(MassProperties(3.1, Vec3(.1,.2,.3),
                     UnitInertia(1.2,1.1,1.3,.01,.02,.03)));

    // A forward and a reversed beam in series, so that the second one's F
    // frame is moving and the velocity Jacobian terms couple across bodies.
    MobilizedBody::CantileverFreeBeam mobod1(matter.updGround(), X_PF,
                                             body, X_BM, 0.8);
    MobilizedBody::CantileverFreeBeam mobod2(mobod1, X_BM, body, X_PF, 1.4,
                                             MobilizedBody::Reverse);

    system.realizeTopology();
    State state = system.getDefaultState();
    mobod1.setQ(state, Vec3(0.4, -0.3, 0.7));
    mobod2.setQ(state, Vec3(-0.6, 0.5, -0.2));
    mobod1.setU(state, Vec3(-3, .4, -.7));
    mobod2.setU(state, Vec3(1.3, -2.1, .9));
    system.realize(state, Stage::Velocity);

    const MobilizedBody* mobods[2] = {&mobod1, &mobod2};
    checkJacobiansByFiniteDifference(system, matter, state, mobods);

    // Change the lengths in the already-realized State. This must invalidate
    // Instance stage, so that re-realizing recomputes X_FM, H_FM, and HDot_FM
    // with the new lengths rather than reusing the cached results from the
    // defaults.
    mobod1.setLength(state, 1.9);
    mobod2.setLength(state, 0.35);
    SimTK_TEST(state.getSystemStage() < Stage::Instance);
    system.realize(state, Stage::Velocity);
    checkJacobiansByFiniteDifference(system, matter, state, mobods);

    // Fit a realizable velocity using the active, non-default beam length.
    const Vec3 targetU(1.3, -0.7, 0.9);
    mobod1.setU(state, targetU);
    system.realize(state, Stage::Velocity);
    const Vec3 targetVelocity = mobod1.getMobilizerVelocity(state)[1];
    // Linear velocity fitting leaves the third speed unchanged.
    mobod1.setU(state, Vec3(-0.2, 0.5, targetU[2]));
    mobod1.setUToFitLinearVelocity(state, targetVelocity);
    system.realize(state, Stage::Velocity);
    SimTK_TEST_EQ(mobod1.getU(state), targetU);
    SimTK_TEST_EQ(mobod1.getMobilizerVelocity(state)[1], targetVelocity);
}

void testVariableMobilizerFrames() {

    // Create a system with two bodies.
    MultibodySystem system;
    SimbodyMatterSubsystem matter(system);
    GeneralForceSubsystem forces(system);
    Body::Rigid body(MassProperties(1.0, Vec3(0), Inertia(1)));

    // Define a free mobilizer with non-zero/non-unity inboard and outboard
    Transform X_PF(Rotation(-1.9, Vec3(-3, 2, 4)), Vec3(-0.33, 0.66, -0.99));
    Transform X_BM(Rotation(0.5, Vec3(2, -5, 1)), Vec3(0.25, -0.50, 0.75));
    MobilizedBody::Free free(matter.Ground(), X_PF, body, X_BM);

    // Inboard and outboard frames should match their defaults.
    system.realizeTopology();
    State state = system.getDefaultState();
    SimTK_TEST_EQ(free.getDefaultInboardFrame(), X_PF);
    SimTK_TEST_EQ(free.getDefaultOutboardFrame(), X_BM);
    SimTK_TEST_EQ(free.getInboardFrame(state), X_PF);
    SimTK_TEST_EQ(free.getOutboardFrame(state), X_BM);

    // Set new inboard and outboard frame transforms.
    Transform newX_PF(Rotation(1.2, Vec3(-1, 2, -3)), Vec3(-0.11, 0.22, -0.33));
    Transform newX_BM(Rotation(-1.7, Vec3(8, -6, -7)), Vec3(0.15, -0.30, 0.45));
    free.setInboardFrame(state, newX_PF);
    free.setOutboardFrame(state, newX_BM);
    // No need to realize here, since we're just pulling directly from the
    // Instance-stage discrete variables.
    SimTK_TEST_EQ(free.getInboardFrame(state), newX_PF);
    SimTK_TEST_EQ(free.getOutboardFrame(state), newX_BM);

    // Now we need to realize to Position, since we're pulling from the cache to
    // perform calculations.
    system.realize(state, Stage::Position);
    Vec3 station(0.1, 0.2, 0.3);
    Vec3 location = free.findStationLocationInGround(state, station);
    const Transform& X_FM = free.getMobilizerTransform(state);
    SimTK_TEST_EQ(location, newX_PF * X_FM * ~newX_BM * station);

    // Grabbing a fresh default state should restore the mobilizer frame
    // defaults.
    state = system.getDefaultState();
    SimTK_TEST_EQ(free.getInboardFrame(state), X_PF);
    SimTK_TEST_EQ(free.getOutboardFrame(state), X_BM);
}

void testVariableEllipsoidRadii() {

    // Create a system with two ellipsoid mobilizers: forward and reverse.
    MultibodySystem system;
    SimbodyMatterSubsystem matter(system);
    GeneralForceSubsystem forces(system);
    Body::Rigid body(MassProperties(1.0, Vec3(0), Inertia(1)));
    Transform X_PF(Rotation(-1.9, Vec3(-3, 2, 4)), Vec3(-0.33, 0.66, -0.99));
    Transform X_BM(Rotation(0.5, Vec3(2, -5, 1)), Vec3(0.25, -0.50, 0.75));
    const Vec3 defaultRadii(0.35, 0.2, 0.45);
    MobilizedBody::Ellipsoid ellipsoidForward(matter.Ground(), X_PF, body, X_BM,
            defaultRadii, MobilizedBody::Forward);
    MobilizedBody::Ellipsoid ellipsoidReverse(matter.Ground(), X_PF, body, X_BM,
            defaultRadii, MobilizedBody::Reverse);

    // The ellipsoid radii should match the defaults.
    system.realizeTopology();
    State state = system.getDefaultState();
    SimTK_TEST_EQ(ellipsoidForward.getRadii(state), defaultRadii);
    SimTK_TEST_EQ(ellipsoidReverse.getRadii(state), defaultRadii);

    // Set new ellipsoid.
    Vec3 newRadiiForward(Vec3(0.11, 0.22, 0.33));
    Vec3 newRadiiReverse(Vec3(0.25, 0.55, 0.75));
    ellipsoidForward.setRadii(state, newRadiiForward);
    ellipsoidReverse.setRadii(state, newRadiiReverse);
    // No need to realize here, since we're just pulling directly from the
    // Instance-stage discrete variables.
    SimTK_TEST_EQ(ellipsoidForward.getRadii(state), newRadiiForward);
    SimTK_TEST_EQ(ellipsoidReverse.getRadii(state), newRadiiReverse);

    // Now we need to realize to Position, since we're pulling from the cache to
    // perform calculations.
    system.realize(state, Stage::Position);
    Vec3 station(0.1, 0.2, 0.3);
    Vec3 location = ellipsoidForward.findStationLocationInGround(state, station);
    const Transform& X_FM = ellipsoidForward.getMobilizerTransform(state);
    SimTK_TEST_EQ(location, X_PF * X_FM * ~X_BM * station);

    // Grabbing a fresh default state should restore the radii defaults.
    state = system.getDefaultState();
    SimTK_TEST_EQ(ellipsoidForward.getRadii(state), defaultRadii);
    SimTK_TEST_EQ(ellipsoidReverse.getRadii(state), defaultRadii);

    // Zero, negative, NaN, and infinite radii are rejected, and leave the
    // radii unchanged.
    const Real invalid[] = {0, -0.1, NaN, Infinity, -Infinity};
    for (const Real r : invalid) {
        for (int i = 0; i < 3; ++i) {
            Vec3 radii = newRadiiForward;
            radii[i] = r;
            SimTK_TEST_MUST_THROW_EXC(ellipsoidForward.setRadii(state, radii),
                                      Exception::APIArgcheckFailed);
            SimTK_TEST_MUST_THROW_EXC(ellipsoidForward.setDefaultRadii(radii),
                                      Exception::APIArgcheckFailed);
        }
    }
    SimTK_TEST_EQ(ellipsoidForward.getRadii(state), defaultRadii);
    SimTK_TEST_EQ(ellipsoidForward.getDefaultRadii(), defaultRadii);
}

void testVariableBeamLength() {

    // Create a system with two cantilever free beam mobilizers: forward and
    // reverse.
    MultibodySystem system;
    SimbodyMatterSubsystem matter(system);
    GeneralForceSubsystem forces(system);
    Body::Rigid body(MassProperties(1.0, Vec3(0), Inertia(1)));
    Transform X_PF(Rotation(-1.9, Vec3(-3, 2, 4)), Vec3(-0.33, 0.66, -0.99));
    Transform X_BM(Rotation(0.5, Vec3(2, -5, 1)), Vec3(0.25, -0.50, 0.75));
    const Real defaultLength = 0.75;
    MobilizedBody::CantileverFreeBeam beamForward(matter.Ground(), X_PF, body,
            X_BM, defaultLength, MobilizedBody::Forward);
    MobilizedBody::CantileverFreeBeam beamReverse(matter.Ground(), X_PF, body,
            X_BM, defaultLength, MobilizedBody::Reverse);

    // The beam lengths should match the defaults.
    system.realizeTopology();
    State state = system.getDefaultState();
    SimTK_TEST_EQ(beamForward.getLength(state), defaultLength);
    SimTK_TEST_EQ(beamReverse.getLength(state), defaultLength);

    // Set new beam lengths.
    Real newLengthForward = 1.35;
    Real newLengthReverse = 0.42;
    beamForward.setLength(state, newLengthForward);
    beamReverse.setLength(state, newLengthReverse);
    // No need to realize here, since we're just pulling directly from the
    // Instance-stage discrete variables.
    SimTK_TEST_EQ(beamForward.getLength(state), newLengthForward);
    SimTK_TEST_EQ(beamReverse.getLength(state), newLengthReverse);

    // Now we need to realize to Position, since we're pulling from the cache to
    // perform calculations.
    system.realize(state, Stage::Position);
    Vec3 station(0.1, 0.2, 0.3);
    Vec3 location = beamForward.findStationLocationInGround(state, station);
    const Transform& X_FM = beamForward.getMobilizerTransform(state);
    SimTK_TEST_EQ(location, X_PF * X_FM * ~X_BM * station);

    // In the undeformed state the M frame origin is offset from Fo along their
    // shared +z axis by the beam length.
    SimTK_TEST_EQ(X_FM.p(), Vec3(0, 0, newLengthForward));

    // For the reversed beam, the mobilizer specification (see the class
    // documentation) defines X_MF, so X_FM is its inverse.
    const Vec3 q(0.3, -0.4, 0.5);
    beamReverse.setQ(state, q);
    system.realize(state, Stage::Position);
    const Transform X_F0M0(
        Rotation(BodyRotationSequence, q[0], XAxis, q[1], YAxis, q[2], ZAxis),
        newLengthReverse * Vec3((2.0/3.0) * q[1], -(2.0/3.0) * q[0],
                                1 - (4.0/15.0) * (q[0]*q[0] + q[1]*q[1])));
    SimTK_TEST_EQ(beamReverse.getMobilizerTransform(state),
                  Transform(~X_F0M0));

    // Grabbing a fresh default state should restore the length defaults.
    state = system.getDefaultState();
    SimTK_TEST_EQ(beamForward.getLength(state), defaultLength);
    SimTK_TEST_EQ(beamReverse.getLength(state), defaultLength);

    // Zero, negative, NaN, and infinite lengths are rejected, and leave the
    // length unchanged.
    const Real invalid[] = {0, -0.1, NaN, Infinity, -Infinity};
    for (const Real length : invalid) {
        SimTK_TEST_MUST_THROW_EXC(beamForward.setLength(state, length),
                                  Exception::APIArgcheckFailed);
        SimTK_TEST_MUST_THROW_EXC(beamForward.setDefaultLength(length),
                                  Exception::APIArgcheckFailed);
    }
    SimTK_TEST_EQ(beamForward.getLength(state), defaultLength);
    SimTK_TEST_EQ(beamForward.getDefaultLength(), defaultLength);
}

int main() {
    SimTK_START_TEST("TestMobilizedBody");
        SimTK_SUBTEST(testCalculationMethods);
        SimTK_SUBTEST(testFittingMethods);
        SimTK_SUBTEST(testWeld);
        SimTK_SUBTEST(testGimbal);
        SimTK_SUBTEST(testBushing);
        SimTK_SUBTEST(testCantileverFreeBeam);
        SimTK_SUBTEST(testCantileverFreeBeamEnergyConservation);
        SimTK_SUBTEST(testMirroredEllipsoid);
        SimTK_SUBTEST(testMirroredEllipsoidJacobians);
        SimTK_SUBTEST(testCantileverFreeBeamJacobians);
        SimTK_SUBTEST(testVariableMobilizerFrames);
        SimTK_SUBTEST(testVariableEllipsoidRadii);
        SimTK_SUBTEST(testVariableBeamLength);
    SimTK_END_TEST();
}
