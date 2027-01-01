// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The square-root information solver of spec 0015, "Estimator", tier H: rows [ a | b ] of a least-squares problem
// min || A x - b ||^2 are buffered and triangularised in batches into the information array [ U | z ] by Householder
// QR, never through the normal equations.
//
//   estimation::Srif srif{ n };
//   for ( ... ) { auto row = srif.row(); row.head( n ) = a; row( n ) = b; }
//   const Eigen::VectorXd x = srif.solve().value();          // U x = z
//   const Eigen::MatrixXd p = srif.covariance().value();     // U^-1 U^-T
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <expected>
#include <format>
#include <optional>

#include <Eigen/Core>
#include <Eigen/QR>

#include "lunorbit/host/error.hpp"

namespace lunorbit::estimation
{

class Srif
{
public:
    // n unknowns; rows are triangularised `batch` at a time.
    explicit Srif( Eigen::Index n, Eigen::Index batch = 1000 )
        : n_{ n }
        , info_( Eigen::MatrixXd::Zero( n, n + 1 ) )
        , buffer_( std::max< Eigen::Index >( batch, 1 ), n + 1 )
    {
    }

    [[nodiscard]] Eigen::Index unknowns() const noexcept { return n_; }

    // The next row [ a | b ], zeroed, to be filled by the caller.
    [[nodiscard]] Eigen::Block< Eigen::MatrixXd, 1, Eigen::Dynamic > row()
    {
        if ( pending_ == buffer_.rows() )
        {
            flush();
        }
        auto r = buffer_.row( pending_++ );
        r.setZero();
        return r;
    }

    // Triangularises the pending rows into [ U | z ]: the QR of the stack [ U z ; a b ] gives the new [ U z ] in its
    // first n rows and, in row n, the part of the residual that no x can remove.
    void flush()
    {
        if ( pending_ == 0 )
        {
            return;
        }
        Eigen::MatrixXd stack( n_ + pending_, n_ + 1 );
        stack.topRows( n_ ) = info_;
        stack.bottomRows( pending_ ) = buffer_.topRows( pending_ );
        const Eigen::HouseholderQR< Eigen::MatrixXd > qr( stack );
        const Eigen::MatrixXd r = qr.matrixQR().topRows( n_ + 1 ).triangularView< Eigen::Upper >();
        info_ = r.topRows( n_ );
        residual_ += r( n_, n_ ) * r( n_, n_ );
        pending_ = 0;
    }

    // The sum of squares of the residuals at the solution, || A x - b ||^2 (after flush).
    [[nodiscard]] double residual() const noexcept { return residual_; }

    // [ U | z ] after flush.
    [[nodiscard]] const Eigen::MatrixXd& information() const noexcept { return info_; }

    // The first unknown that the rows do not determine: a diagonal element of U below 1e-12 of the largest.
    [[nodiscard]] std::optional< Eigen::Index > deficient()
    {
        flush();
        const Eigen::VectorXd d = info_.leftCols( n_ ).diagonal().cwiseAbs();
        const double largest = n_ > 0 ? d.maxCoeff() : 0.0;
        for ( Eigen::Index j = 0; j < n_; ++j )
        {
            if ( !( d[j] > 1e-12 * largest ) )
            {
                return j;
            }
        }
        return std::nullopt;
    }

    // Solves U x = z; a rank deficiency (deficient()) is an error naming the unknown.
    [[nodiscard]] std::expected< Eigen::VectorXd, Error > solve()
    {
        flush();
        if ( auto ok = check_rank(); !ok )
        {
            return std::unexpected{ ok.error() };
        }
        return Eigen::VectorXd{ info_.leftCols( n_ ).triangularView< Eigen::Upper >().solve( info_.col( n_ ) ) };
    }

    // The covariance U^-1 U^-T of the solution.
    [[nodiscard]] std::expected< Eigen::MatrixXd, Error > covariance()
    {
        flush();
        if ( auto ok = check_rank(); !ok )
        {
            return std::unexpected{ ok.error() };
        }
        const Eigen::MatrixXd inverse =
            info_.leftCols( n_ ).triangularView< Eigen::Upper >().solve( Eigen::MatrixXd::Identity( n_, n_ ) );
        return Eigen::MatrixXd{ inverse * inverse.transpose() };
    }

private:
    [[nodiscard]] std::expected< void, Error > check_rank()
    {
        if ( const auto j = deficient() )
        {
            return std::unexpected{ Error{
                .component = "estimation.srif",
                .message = std::format( "rank deficient: unknown {} is not determined by the data", *j ) } };
        }
        return {};
    }

    Eigen::Index n_;
    Eigen::MatrixXd info_;   // [ U | z ]
    Eigen::MatrixXd buffer_; // pending rows [ a | b ]
    Eigen::Index pending_{ 0 };
    double residual_{ 0.0 };
};

} // namespace lunorbit::estimation
