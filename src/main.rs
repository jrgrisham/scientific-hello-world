use std::io;

// f(x) = (x-1)^2 - 2
// f'(x) = d/dx[(x-1)^2] = 2(x-1)

/// Some quadratic function
fn f(x: f64) -> f64 {
    let xshift = x - 1.0;
    xshift * xshift - 2.0
}

/// Function for computing the first order finite difference approximation of a derivative.
fn fdm(f: fn(f64) -> f64, x: f64 , dx: f64) -> f64 {
    let fp = f(x + dx);
    let f = f(x);
    (fp - f) / dx
}

/// Finds the closest root using finite differences and Newton's method.
fn newton(f: fn(f64) -> f64, x0: f64, tol: f64) -> Result<f64,String> {

    // Declare variables.
    const MAX_ITER: usize = 20;
    let mut step_size = 10.0;
    let mut xn = x0;
    let mut xnp1 = -1.0;
    let mut counter = 0;

    // Perform Newton update until step size falls below the given tolerance
    // or we run out of iterations.
    while step_size > tol && counter < MAX_ITER {

        // Compute finite difference approximation.
        let dfdx = fdm(f,xn,1e-8);
        if !dfdx.is_finite() {
            return Err(String::from("Finite difference approximation not finite."))
        }

        // Perform Newton update.
        xnp1 = xn - f(xn) / dfdx;

        // Print some information.
        println!("n = {counter:2}, x_n = {xn:9.4}, x_(n+1) = {xnp1:9.4}");

        // Update step size and x_n.
        step_size = (xnp1 - xn).abs();
        xn = xnp1;

        counter += 1;
    }

    if step_size > tol && counter == MAX_ITER {
        return Err(String::from("Failed to converge."));
    } else {
        return Ok(xnp1);
    }

}

fn main() {

    // Ask the user for an initial guess.
    println!("Enter an initial guess for the root.");
    let mut input = String::new();
    io::stdin()
        .read_line(&mut input)
        .expect("Failed to read line.");

    // Parse.
    let x0: f64 = match input.trim().parse() {
        Ok(num) => num,
        Err(_) => panic!("Invalid input."),
    };
    println!("You entered {x0:.4} as the initial guess.\n");

    // Call Newton's method.
    let root = match newton(f,x0,1.0e-3) {
        Ok(r) => r,
        Err(e) => panic!("Newton's method failed with error: {}", e),
    };
    println!("\nRoot found at {}\n", root);

}
